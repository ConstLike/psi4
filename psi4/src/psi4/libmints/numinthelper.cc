#include "numinthelper.h"
#include "psi4/libfock/cubature.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libfock/points.h"
#include "psi4/libfock/dft_integrators.h"
#include "psi4/libfock/sap.h"
#include "psi4/libpsi4util/process.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {

NumIntHelper::NumIntHelper(std::shared_ptr<DFTGrid> numint_grid) : print_(0), nthread_(1), numint_grid_(numint_grid) {
#ifdef _OPENMP
    nthread_ = Process::environment.get_n_threads();
#endif

    Options& options_ = Process::environment.options;
    print_ = options_.get_int("PRINT");
}

namespace {

struct GridFunction {
    int n_output;
    const std::vector<SharedMatrix>& grid_data;
    GridFunction(const std::vector<SharedMatrix>& grid_data)
        : n_output(grid_data[0]->rowspi()[0]), grid_data(grid_data) {}

    /// output[atom or 0][idata] -= sum_g f[idata][g] rho[g] w[g] over the points g of the block.
    void accumulate(size_t iblock, const std::shared_ptr<BlockOPoints>& block, const double* rho,
                    bool sum_over_atoms, SharedMatrix& output) const {
        double** data_block = grid_data[iblock]->pointer();
        const size_t n_data = static_cast<size_t>(n_output);
        double* out = output->pointer()[sum_over_atoms ? 0 : block->parent_atom()];
        for (size_t idata = 0; idata < n_data; ++idata) {
            for (int ig = 0; ig < block->npoints(); ++ig) {
                out[idata] -= data_block[idata][ig] * rho[ig] * block->w()[ig];
            }
        }
    }
};

inline void gradient_integrator(std::shared_ptr<BasisSet> primary, std::shared_ptr<BlockOPoints> block,
                                    const SharedVector& potential, std::shared_ptr<PointFunctions> pworker,
                                    SharedMatrix G, SharedMatrix D, SharedMatrix U) {
    // => Setup scratch pointers, and associated variables <= //
    auto Gp = G->pointer();

    auto Up = U->pointer();
    auto Tp = pworker->scratch()[0]->pointer();
    auto Dp = D->pointer();

    auto max_functions = U->ncol();

    // Block data
    auto npoints = block->npoints();
    auto w = block->w();
    const auto& function_map = block->functions_local_to_global();
    auto nlocal = function_map.size();

    // Points data
    auto phi = pworker->basis_value("PHI")->pointer();
    auto phi_x = pworker->basis_value("PHI_X")->pointer();
    auto phi_y = pworker->basis_value("PHI_Y")->pointer();
    auto phi_z = pworker->basis_value("PHI_Z")->pointer();
    auto coll_funcs = pworker->basis_value("PHI")->ncol();

    // Potential data
    auto& vp = *potential;

    // Potential contribution
    for (int P = 0; P < npoints; P++) {
        std::fill(Tp[P], Tp[P] + nlocal, 0.0);
        C_DAXPY(nlocal, -2.0 * vp[P] * w[P], phi[P], 1, Tp[P], 1);
    }

    // U := einsum("pm, mn -> pn")
    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, Tp[0], max_functions, Dp[0], max_functions, 0.0, Up[0],
            max_functions);

    //                                      ∂
    // dE += einsum("pn, pnx, ni -> ix", U, -- φ, δ)
    //                                      ∂x
    for (int ml = 0; ml < nlocal; ml++) {
        auto A = primary->function_to_center(function_map[ml]);
        Gp[A][0] += C_DDOT(npoints, &Up[0][ml], max_functions, &phi_x[0][ml], coll_funcs);
        Gp[A][1] += C_DDOT(npoints, &Up[0][ml], max_functions, &phi_y[0][ml], coll_funcs);
        Gp[A][2] += C_DDOT(npoints, &Up[0][ml], max_functions, &phi_z[0][ml], coll_funcs);
    }
}

/// For every density D_k of the batch: output_k[atom or 0][idata] = -sum_g f[idata][g] rho_k[g] w[g],
/// rho_k[g] = sum_mn phi_m[g] D_k[m][n] phi_n[g] with the lower triangle of D_k read for both triangles.
/// One pass over the grid: the basis functions of a block are evaluated once for the batch.
std::vector<SharedMatrix> evaluate_density_integrals(const std::shared_ptr<DFTGrid>& numint_grid, int nthread,
                                                     bool sum_over_atoms, const GridFunction& integrand,
                                                     const std::vector<SharedMatrix>& D) {
    const int max_points = numint_grid->max_points();
    const int max_functions = numint_grid->max_functions();
    const std::shared_ptr<BasisSet> basisset = numint_grid->primary();
    const int n_components = sum_over_atoms ? 1 : basisset->molecule()->natom();
    const size_t m = D.size();

    // Per thread: the basis functions on the points, the local density, the density on the points and
    // the integrals of the m densities.
    std::vector<std::shared_ptr<PointFunctions>> workers;
    std::vector<SharedMatrix> D_local;
    std::vector<std::vector<double>> rho(nthread, std::vector<double>(max_points));
    std::vector<std::vector<SharedMatrix>> integral_local(nthread);
    for (int i = 0; i < nthread; i++) {
        auto worker = std::make_shared<SAPFunctions>(basisset, max_points, max_functions);
        worker->set_ansatz(0);
        workers.push_back(worker);
        D_local.push_back(std::make_shared<Matrix>("D local", max_functions, max_functions));
        for (size_t k = 0; k < m; ++k)
            integral_local[i].push_back(std::make_shared<Matrix>("Integral Temp", n_components, integrand.n_output));
    }

#pragma omp parallel for schedule(guided) num_threads(nthread)
    for (size_t Q = 0; Q < numint_grid->blocks().size(); Q++) {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        std::shared_ptr<BlockOPoints> block = numint_grid->blocks()[Q];
        std::shared_ptr<PointFunctions> worker = workers[rank];
        worker->compute_points(block, false);

        const int npoints = block->npoints();
        const std::vector<int>& function_map = block->functions_local_to_global();
        const int nlocal = function_map.size();
        double** phip = worker->basis_value("PHI")->pointer();
        const size_t coll_funcs = worker->basis_value("PHI")->ncol();
        double** Tp = worker->scratch()[0]->pointer();
        double** D2p = D_local[rank]->pointer();

        for (size_t k = 0; k < m; ++k) {
            double** Dp = D[k]->pointer();
            for (int ml = 0; ml < nlocal; ml++) {
                const int mg = function_map[ml];
                for (int nl = 0; nl <= ml; nl++) {
                    const double Dval = Dp[mg][function_map[nl]];
                    D2p[ml][nl] = Dval;
                    D2p[nl][ml] = Dval;
                }
            }
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phip[0], coll_funcs, D2p[0], max_functions, 0.0, Tp[0],
                    max_functions);
            for (int P = 0; P < npoints; P++) rho[rank][P] = C_DDOT(nlocal, phip[P], 1, Tp[P], 1);
            integrand.accumulate(Q, block, rho[rank].data(), sum_over_atoms, integral_local[rank][k]);
        }
    }

    for (int rank = 1; rank < nthread; rank++)
        for (size_t k = 0; k < m; ++k) integral_local[0][k]->add(integral_local[rank][k]);
    return integral_local[0];
}

}  // namespace

SharedVector NumIntHelper::density_integral(const std::vector<SharedMatrix>& grid_data, const SharedMatrix& D) const {
    if (numint_grid_->blocks().size() != grid_data.size()) {
        throw PSIEXCEPTION("Mismatch of grid data size and DFT integration blocks.");
    }
    timer_on("NumIntHelper: density_integral");
    const bool sum_over_atoms = true;
    auto Vout = evaluate_density_integrals(numint_grid_, nthread_, sum_over_atoms, GridFunction(grid_data), {D})[0];
    timer_off("NumIntHelper: density_integral");
    return Vout->get_row(0, 0);
}

SharedMatrix NumIntHelper::dd_density_integral(const std::vector<SharedMatrix>& grid_data,
                                               const SharedMatrix& D) const {
    return dd_density_integrals(grid_data, {D})[0];
}

SharedMatrix NumIntHelper::potential_integral(const std::vector<SharedVector>& grid_data) const {
    return potential_integrals({grid_data})[0];
}

SharedMatrix NumIntHelper::potential_gradient(const std::vector<SharedVector>& grid_data,
                                              const SharedMatrix& D) const {
    if (numint_grid_->blocks().size() != grid_data.size()) {
        throw PSIEXCEPTION("Mismatch of grid data size and DFT integration blocks.");
    }
    timer_on("NumIntHelper: potential_gradient");
    const int max_points = numint_grid_->max_points();
    const int max_functions = numint_grid_->max_functions();
    std::shared_ptr<BasisSet> basisset = numint_grid_->primary();
    const int natom = basisset->molecule()->natom();

    std::vector<std::shared_ptr<PointFunctions>> numint_point_workers;
    std::vector<SharedMatrix> G_local, U_local;
    for (size_t i = 0; i < nthread_; i++) {
        G_local.push_back(std::make_shared<Matrix>("G Temp", natom, 3));
        U_local.push_back(std::make_shared<Matrix>("U Temp", max_points, max_functions));
        auto point_tmp = std::make_shared<SAPFunctions>(basisset, max_points, max_functions);
        point_tmp->set_ansatz(0);
        point_tmp->set_deriv(1);
        numint_point_workers.push_back(point_tmp);
    }

    int rank = 0;
    // Traverse the blocks of points
#pragma omp parallel for private(rank) schedule(dynamic) num_threads(nthread_)
    for (size_t Q = 0; Q < numint_grid_->blocks().size(); Q++) {
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Extract per-thread info
        std::shared_ptr<BlockOPoints> block = numint_grid_->blocks()[Q];
        std::shared_ptr<PointFunctions> worker = numint_point_workers[rank];

        // Compute data on grid points
        parallel_timer_on("Properties", rank);
        worker->compute_points(block, false);

        const std::vector<int>& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        auto D_local = std::make_shared<Matrix>("Dlocal", max_functions, max_functions);
        double** Dp = D->pointer();
        double** D2p = D_local->pointer();
        for (int ml = 0; ml < nlocal; ml++) {
            int mg = function_map[ml];
            for (int nl = 0; nl <= ml; nl++) {
                int ng = function_map[nl];
                double Dval = Dp[mg][ng];
                D2p[ml][nl] = Dval;
                D2p[nl][ml] = Dval;
            }
        }
        parallel_timer_off("Properties", rank);

        parallel_timer_on("finish operator", rank);
        gradient_integrator(basisset, block, grid_data[Q], worker, G_local[rank], D_local, U_local[rank]);
        parallel_timer_off("finish operator", rank);
    }  // grid blocks
    // Sum up the matrix
    auto G = std::make_shared<Matrix>("NumIntHelper Gradient", natom, 3);
    for (auto const& val : G_local) {
        G->add(val);
    }
    if (print_ > 2) G->print();
    timer_off("NumIntHelper: potential_gradient");
    return G;
}

std::vector<SharedMatrix> NumIntHelper::dd_density_integrals(const std::vector<SharedMatrix>& grid_data,
                                                             const std::vector<SharedMatrix>& D) const {
    if (numint_grid_->blocks().size() != grid_data.size()) {
        throw PSIEXCEPTION("Mismatch of grid data size and DFT integration blocks.");
    }
    timer_on("NumIntHelper: dd_density_integral");
    auto Vout = evaluate_density_integrals(numint_grid_, nthread_, false, GridFunction(grid_data), D);
    timer_off("NumIntHelper: dd_density_integral");
    return Vout;
}

std::vector<SharedMatrix> NumIntHelper::potential_integrals(
    const std::vector<std::vector<SharedVector>>& grid_data) const {
    for (const auto& data : grid_data)
        if (numint_grid_->blocks().size() != data.size()) {
            throw PSIEXCEPTION("Mismatch of grid data size and DFT integration blocks.");
        }
    timer_on("NumIntHelper: potential_integral");
    const int max_points = numint_grid_->max_points();
    const int max_functions = numint_grid_->max_functions();
    std::shared_ptr<BasisSet> basisset = numint_grid_->primary();
    const size_t m = grid_data.size();

    std::vector<std::shared_ptr<PointFunctions>> numint_point_workers;
    std::vector<SharedMatrix> V_local;
    for (size_t i = 0; i < nthread_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
        auto point_tmp = std::make_shared<SAPFunctions>(basisset, max_points, max_functions);
        point_tmp->set_ansatz(0);
        numint_point_workers.push_back(point_tmp);
    }

    std::vector<SharedMatrix> V_AO;
    for (size_t k = 0; k < m; ++k)
        V_AO.push_back(std::make_shared<Matrix>("V(PC) operator", basisset->nbf(), basisset->nbf()));

    // Traverse the blocks of points: the basis functions of a block are evaluated once for the batch
#pragma omp parallel for schedule(guided) num_threads(nthread_)
    for (size_t Q = 0; Q < numint_grid_->blocks().size(); Q++) {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        std::shared_ptr<BlockOPoints> block = numint_grid_->blocks()[Q];
        std::shared_ptr<PointFunctions> worker = numint_point_workers[rank];
        worker->compute_points(block, false);

        double** V2p = V_local[rank]->pointer();
        const std::vector<int>& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        for (size_t k = 0; k < m; ++k) {
            // V_local[mn] = sum_g phi_m[g] v[g] phi_n[g] (lower triangle)
            dft_integrators::sap_integrator(block, grid_data[k][Q], worker, V_local[rank]);

            double** Vp = V_AO[k]->pointer();
            for (int ml = 0; ml < nlocal; ml++) {
                int mg = function_map[ml];
                for (int nl = 0; nl < ml; nl++) {
                    int ng = function_map[nl];
#pragma omp atomic update
                    Vp[mg][ng] += V2p[ml][nl];
#pragma omp atomic update
                    Vp[ng][mg] += V2p[ml][nl];
                }
#pragma omp atomic update
                Vp[mg][mg] += V2p[ml][ml];
            }
        }
    }
    timer_off("NumIntHelper: potential_integral");
    return V_AO;
}
}  // namespace psi
