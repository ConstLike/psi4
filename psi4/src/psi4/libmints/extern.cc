/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */
#include "psi4/libmints/extern.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/potential.h"
#include "psi4/libmints/potentialint.h"
#include "psi4/libciomr/libciomr.h"
#include "psi4/libqt/qt.h"
#include "psi4/physconst.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <cmath>
#include <map>

#ifdef _OPENMP
#include <omp.h>
#endif


namespace psi {

ExternalPotential::ExternalPotential() : debug_(0), print_(1) {}

ExternalPotential::~ExternalPotential() {}

void ExternalPotential::clear() {
    charges_.clear();
    gaussians_.clear();
}

void ExternalPotential::addCharge(double Z, double x, double y, double z) {
    charges_.push_back(std::make_tuple(Z, x, y, z));
}

void ExternalPotential::addGaussian(std::shared_ptr<BasisSet> basis, SharedVector coefs) {
    gaussians_.push_back(std::make_pair(basis, coefs));
}

SharedMatrix ExternalPotential::gradient_on_charges() { return gradient_on_charges_; }

const std::vector<SharedMatrix> ExternalPotential::gradients_on_gaussians() { return gradients_on_gaussians_; }

void ExternalPotential::print(const std::string& out) const {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    printer->Printf("   => External Potential Field: %s <= \n\n", name_.c_str());

    // Charges
    if (charges_.size()) {
        printer->Printf("    > Charges [e] [a0] < \n\n");
        printer->Printf("     %10s %10s %10s %10s\n", "Z", "x", "y", "z");
        for (size_t i = 0; i < charges_.size(); i++) {
            printer->Printf("     %10.5f %10.5f %10.5f %10.5f\n", std::get<0>(charges_[i]), std::get<1>(charges_[i]),
                            std::get<2>(charges_[i]), std::get<3>(charges_[i]));
        }
        printer->Printf("\n");
    }

    // Bases
    if (gaussians_.size()) {
        printer->Printf("    > Diffuse Bases < \n\n");
        for (size_t i = 0; i < gaussians_.size(); i++) {
            printer->Printf("    Molecule %zu\n\n", i + 1);
            gaussians_[i].first->molecule()->print();
            printer->Printf("    Basis %zu\n\n", i + 1);
            gaussians_[i].first->print_by_level(out, print_);
            if (print_ > 2) {
                printer->Printf("    Density Coefficients %zu\n\n", i + 1);
                gaussians_[i].second->print();
            }
        }
    }

    // Matrix
    if (matrix_) {
        printer->Printf("    > One-Electron Potential Matrix < \n\n");
        printer->Printf("  Hellmann-Feynman contributions to the gradient from user-provided 1e potential"
                        "\n  matrices cannot be calculated by Psi4 and must be calculated by the user.\n\n");
        matrix_->print();
    }
}

SharedMatrix ExternalPotential::computePotentialMatrix(std::shared_ptr<BasisSet> basis) {
    auto nbf = basis->nbf();
    auto V = std::make_shared<Matrix>("External Potential", nbf, nbf);
    auto fact = std::make_shared<IntegralFactory>(basis, basis, basis, basis);

    // Thread count
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = Process::environment.get_n_threads();
#endif

    // Monopoles
    if (charges_.size()) {
        // Make a vector of charge-coordinate pairs for the point charges.
        std::vector<std::pair<double, std::array<double, 3>>> Qxyz;
        for (const auto& [Q, x, y, z] : charges_) {Qxyz.emplace_back(Q, std::array{x, y, z});}

        std::vector<std::shared_ptr<PotentialInt> > pot;
        for (size_t t = 0; t < nthreads; ++t) {
            pot.push_back(std::shared_ptr<PotentialInt>(static_cast<PotentialInt *>(fact->ao_potential().release())));
            pot[t]->set_charge_field(Qxyz);
        }

        // Monopole potential is symmetric, so generate unique pairs of shells
        const auto& ij_pairs = pot[0]->shellpairs();

        // Calculate monopole potential; every shell pair writes its own block of V and the transposed block
        auto Vp = V->pointer();
#pragma omp parallel for schedule(guided) num_threads(nthreads)
        for (size_t p = 0; p < ij_pairs.size(); ++p) {
            auto [i, j] = ij_pairs[p];
            auto ni = basis->shell(i).nfunction();
            auto nj = basis->shell(j).nfunction();
            auto index_i = basis->shell(i).function_index();
            auto index_j = basis->shell(j).function_index();

            size_t rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif

            pot[rank]->compute_shell(i, j);
            const auto* buffer = pot[rank]->buffers()[0];

            size_t index = 0;
            for (size_t ii = index_i; ii < (index_i + ni); ++ii) {
                for (size_t jj = index_j; jj < (index_j + nj); ++jj) {
                    Vp[ii][jj] = Vp[jj][ii] = buffer[index++];
                }
            }
        } // p
    }

    // Diffuse Bases
    auto zero = BasisSet::zero_ao_basis_set();
    // This structured binding ranged loop does not currently pass with OpenMP on Windows and Mac.
    //for (const auto& [aux, d] : gaussians_) {
    for (int i = 0; i < gaussians_.size(); i++) {
        const auto& aux = gaussians_[i].first;
        const auto& d = gaussians_[i].second;

        auto fact2 = std::make_shared<IntegralFactory>(aux, zero, basis, basis);
        std::vector<std::shared_ptr<TwoBodyAOInt> > eri(nthreads);
        eri[0] = std::shared_ptr<TwoBodyAOInt>(fact2->eri());
        for (int t = 1; t < nthreads; t++) eri[t] = std::shared_ptr<TwoBodyAOInt>(eri.front()->clone());
        auto V_diffuse = std::make_shared<Matrix>("External Potential (Diffuses)", nbf, nbf);
        auto Vp = V_diffuse->pointer();
        const auto& shell_pairs = eri[0]->shell_pairs();
        auto npairs = shell_pairs.size();
        auto dp = d->pointer();

        // Lower Triangle; every shell pair writes its own block of V_diffuse, summed over the auxiliary shells
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (long int MN = 0L; MN < static_cast<long int>(npairs); MN++) {
            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            auto pair = shell_pairs[MN];
            auto [M, N] = pair;

            auto nM = basis->shell(M).nfunction();
            auto oM = basis->shell(M).function_index();

            auto nN = basis->shell(N).nfunction();
            auto oN = basis->shell(N).function_index();

            for (int P = 0; P < aux->nshell(); P++) {
                auto nP = aux->shell(P).nfunction();
                auto oP = aux->shell(P).function_index();

                eri[rank]->compute_shell(P, 0, M, N);
                const auto* buffer = eri[rank]->buffer();

                for (int p = 0, index = 0; p < nP; p++) {
                    for (int m = 0; m < nM; m++) {
                        for (int n = 0; n < nN; n++, ++index) {
                            Vp[m + oM][n + oN] += dp[p + oP] * buffer[index];
                        }
                    }
                }
            }
        }
        for (size_t i = 0; i < nbf; i++) {
            for (size_t j = i+1; j < nbf; j++) {
                Vp[i][j] = Vp[j][i];
            }
        }
        V->add(V_diffuse);
    }

    // User-provided one-electron potential matrix
    if (matrix_) {
        if (matrix_->rowdim() != matrix_->coldim())
            throw PSIEXCEPTION("ExternalPotential: user-provided 1e potential matrix must be a square matrix.");
        if (V->coldim() != matrix_->coldim())
            throw PSIEXCEPTION("ExternalPotential: user-provided 1e potential matrix must be nbf x nbf.");
        V->add(matrix_);
    }

    return V;
}

namespace {

// Gradient of sum_s sum_A w_ts Z_A / |r_s - R_A| for the sets t of site weights (weights[t][s]), the sites
// r_s in xyz (nsite x 3, row-major):
//   atoms[t][A] += w_ts Z_A (r_s - R_A) / |r_s - R_A|^3,   sites[t][s] -= the same.
void add_nucleus_site_gradient(const Molecule& mol, size_t nsite, const double* xyz,
                               const std::vector<std::vector<double>>& weights, const std::vector<double**>& atoms,
                               const std::vector<double**>& sites) {
    for (size_t site = 0; site < nsite; ++site) {
        for (int A = 0; A < mol.natom(); ++A) {
            const double x = xyz[3 * site] - mol.x(A), y = xyz[3 * site + 1] - mol.y(A), z = xyz[3 * site + 2] - mol.z(A);
            const double r2 = x * x + y * y + z * z;
            const double factor = mol.Z(A) / (r2 * std::sqrt(r2));
            const double g[3] = {factor * x, factor * y, factor * z};
            for (size_t t = 0; t < weights.size(); ++t) {
                for (int k = 0; k < 3; ++k) {
                    atoms[t][A][k] += weights[t][site] * g[k];
                    sites[t][site][k] -= weights[t][site] * g[k];
                }
            }
        }
    }
}

}  // namespace

SharedMatrix ExternalPotential::computePotentialGradients(std::shared_ptr<BasisSet> basis, std::shared_ptr<Matrix> Dt,
                                                          bool nuclear) {
    return computePotentialGradients(basis, std::vector<SharedMatrix>{Dt}, {nuclear ? 1.0 : 0.0})[0].at("GRADIENT");
}

std::vector<std::map<std::string, SharedMatrix>> ExternalPotential::computePotentialGradients(
    std::shared_ptr<BasisSet> basis, const std::vector<SharedMatrix>& D, const std::vector<double>& s) {
    const size_t ntarget = D.size();
    if (s.size() != ntarget) throw PSIEXCEPTION("ExternalPotential: one weight of the nuclear part per density.");
    if (ntarget == 0) return {};

    SharedMolecule mol = basis->molecule();
    auto natom = mol->natom();
    auto ncharge = charges_.size();
    const bool nuclear = std::any_of(s.begin(), s.end(), [](double weight) { return weight != 0.0; });

    // The density-independent part (nuclei - charges, nuclei - diffuse charges), common to the targets.
    auto nuclear_on_atoms = std::make_shared<Matrix>("External Potential Gradient", natom, 3);
    auto nuclear_on_charges = std::make_shared<Matrix>("Gradient on Embedded Point Charges", ncharge, 3);
    // The electronic part of every target.
    std::vector<SharedMatrix> grad_on_atoms(ntarget), grad_on_charges(ntarget);
    std::vector<std::vector<SharedMatrix>> grad_on_diffuses(ntarget);
    std::vector<double**> Dp(ntarget);
    for (size_t t = 0; t < ntarget; t++) {
        grad_on_atoms[t] = std::make_shared<Matrix>("External Potential Gradient", natom, 3);
        grad_on_charges[t] = std::make_shared<Matrix>("Gradient on Embedded Point Charges", ncharge, 3);
        Dp[t] = D[t]->pointer();
    }

    auto Gap = nuclear_on_atoms->pointer();
    auto Gcp = nuclear_on_charges->pointer();

    // Make a vector of charge-coordinate pairs for the embedded point charges.
    std::vector<std::pair<double, std::array<double, 3>>> Qxyz;
    for (const auto& [Q, x, y, z] : charges_) {Qxyz.emplace_back(Q, std::array{x, y, z});}
    // Make a vector of charge-coordinate pairs for the point nuclei.
    std::vector<std::pair<double, std::array<double, 3>>> Zxyz;
    for (int A = 0; A < natom; A++) {
        Zxyz.emplace_back(mol->Z(A), std::array{mol->x(A), mol->y(A), mol->z(A)});
    }

    // Thread count
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = Process::environment.get_n_threads();
#endif

    // Per thread: the blocks perm * D_t of the shell pair.
    const size_t npair = ShellPairRange::max_size(*basis);
    std::vector<std::vector<double>> Dblocks(nthreads, std::vector<double>(ntarget * npair));

    if (ncharge > 0) {
        if (nuclear) {
            std::vector<double> xyz, charges;
            for (const auto& [Q, Qx, Qy, Qz] : charges_) {
                xyz.insert(xyz.end(), {Qx, Qy, Qz});
                charges.push_back(Q);
            }
            add_nucleus_site_gradient(*mol, ncharge, xyz.data(), {charges}, {Gap}, {Gcp});
        }

        // Electronic part.
        auto fact = std::make_shared<IntegralFactory>(basis, basis, basis, basis);

        // Potential derivatives. Per thread and target: natom x 3 on the atoms, then ncharge x 3 on the charges.
        const size_t nsite = natom + ncharge;
        std::vector<std::shared_ptr<PotentialInt> > Vint;
        std::vector<std::vector<double>> G_temps(nthreads, std::vector<double>(ntarget * nsite * 3, 0.0));
        for (int t = 0; t < nthreads; t++) {
            Vint.push_back(std::shared_ptr<PotentialInt>(dynamic_cast<PotentialInt *>(fact->ao_potential(1).release())));
            Vint[t]->set_charge_field(Qxyz);
        }

        // Lower Triangle
        const auto &PQ_pairs = Vint[0]->shellpairs();

#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (long int PQ = 0L; PQ < PQ_pairs.size(); PQ++) {
            auto [P, Q] = PQ_pairs[PQ];

            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            Vint[rank]->compute_shell_deriv1(P, Q);
            const auto& buffers = Vint[rank]->buffers();

            const ShellPairRange range(*basis, P, Q);
            const int n = range.size();

            double perm = (P == Q ? 1.0 : 2.0);

            double* Dblock = Dblocks[rank].data();
            for (size_t t = 0; t < ntarget; t++) range.gather_block(Dp[t], perm, Dblock + t * npair);

            // buffers: 3 of the bra center, 3 of the ket center, then 3 per charge.
            double* G = G_temps[rank].data();
            for (size_t t = 0; t < ntarget; t++) {
                double* Ga = G + t * nsite * 3;
                for (int k = 0; k < 3; k++) {
                    Ga[range.cP * 3 + k] += block_dot(n, Dblock + t * npair, buffers[k]);
                    Ga[range.cQ * 3 + k] += block_dot(n, Dblock + t * npair, buffers[3 + k]);
                }
            }
            for (size_t ext = 0; ext < ncharge; ext++) {
                for (int k = 0; k < 3; k++) {
                    const double* buffer = buffers[ext * 3 + 6 + k];
                    for (size_t t = 0; t < ntarget; t++) {
                        G[(t * nsite + natom + ext) * 3 + k] += block_dot(n, Dblock + t * npair, buffer);
                    }
                }
            }
        }
        for (int thread = 0; thread < nthreads; thread++) {
            for (size_t t = 0; t < ntarget; t++) {
                const double* G = G_temps[thread].data() + t * nsite * 3;
                C_DAXPY(natom * 3, 1.0, G, 1, grad_on_atoms[t]->pointer()[0], 1);
                C_DAXPY(ncharge * 3, 1.0, G + natom * 3, 1, grad_on_charges[t]->pointer()[0], 1);
            }
        }
    }

    auto zero = BasisSet::zero_ao_basis_set();
    // Indexed loop: structured bindings in a range-for do not pass with OpenMP on Windows and Mac.
    for (int i = 0; i < gaussians_.size(); i++) {
        const auto& aux = gaussians_[i].first;
        const auto& d = gaussians_[i].second;

        const int naux_shell = aux->nshell();
        auto nuclear_on_diffuses = std::make_shared<Matrix>("Gradient on Embedded Diffuse Charges", naux_shell, 3);
        auto Gdp = nuclear_on_diffuses->pointer();

        auto fact2 = std::make_shared<IntegralFactory>(aux, zero, basis, basis);
        auto dp = d->pointer();

        // Start with the interaction between diffuse charges and nuclei.
        if (nuclear) {
            auto fact = std::make_shared<IntegralFactory>(aux, zero, zero, zero);
            std::shared_ptr<PotentialInt> pot(dynamic_cast<PotentialInt *>(fact->ao_potential(1).release()));
            pot->set_charge_field(Zxyz);
            for (int P = 0; P < aux->nshell(); P++) {
                pot->compute_shell_deriv1(P, 0);
                const auto& buffers = pot->buffers();

                auto cP = aux->shell(P).ncenter();
                auto nP = aux->shell(P).nfunction();
                auto oP = aux->shell(P).function_index();

                const auto *ref0 = buffers[0];
                const auto *ref1 = buffers[1];
                const auto *ref2 = buffers[2];
                std::vector<const double*> refa(3*natom);
                for (int A = 0; A < natom; A++) {
                    refa[A*3] = buffers[A*3 + 6];
                    refa[A*3 + 1] = buffers[A*3 + 7];
                    refa[A*3 + 2] = buffers[A*3 + 8];
                }
                for (int p = 0; p < nP; p++) {
                    auto coef = dp[p + oP];
                    Gdp[cP][0] += coef * (*ref0++);
                    Gdp[cP][1] += coef * (*ref1++);
                    Gdp[cP][2] += coef * (*ref2++);
                    const auto** refap = &refa[0];
                    for (int A = 0; A < natom; A++) {
                        Gap[A][0] += coef * (*refap[A*3]++);
                        Gap[A][1] += coef * (*refap[A*3 + 1]++);
                        Gap[A][2] += coef * (*refap[A*3 + 2]++);
                    }
                }
            }
        }

        std::vector<std::shared_ptr<TwoBodyAOInt> > eri(nthreads);
        eri[0] = std::shared_ptr<TwoBodyAOInt>(fact2->eri(1));
        for (int t = 1; t < nthreads; t++) eri[t] = std::shared_ptr<TwoBodyAOInt>(eri.front()->clone());
        // Per thread and target: natom x 3 on the atoms, then naux_shell x 3 on the diffuse charges; per thread
        // the nine derivative buffers contracted with the charge coefficients.
        const size_t nsite = natom + naux_shell;
        std::vector<std::vector<double>> G_temps(nthreads, std::vector<double>(ntarget * nsite * 3, 0.0));
        std::vector<std::vector<double>> contracted(nthreads, std::vector<double>(9 * npair));
        const auto& shell_pairs = eri[0]->shell_pairs();
        auto npairs = shell_pairs.size();

        // Diffuse charges - electrons: shell pairs MN in parallel, auxiliary shells P inside.
        // c_b[mn] = sum_p d[p] buffer_b[p][mn]; b = 0..2 derivative on the charge shell (contracted with the
        // densities per P), 3..5 on center M, 6..8 on center N (summed over P, contracted once per pair).
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (long int MN = 0L; MN < static_cast<long int>(npairs); MN++) {
            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            auto pair = shell_pairs[MN];
            auto [M, N] = pair;

            const ShellPairRange range(*basis, M, N);
            const int n = range.size();

            double perm = (M == N ? 1.0 : 2.0);

            double* Dblock = Dblocks[rank].data();
            for (size_t t = 0; t < ntarget; t++) range.gather_block(Dp[t], perm, Dblock + t * npair);

            double* G = G_temps[rank].data();
            double* c = contracted[rank].data();
            std::fill(c + 3 * npair, c + 9 * npair, 0.0);

            for (int P = 0; P < naux_shell; P++) {
                eri[rank]->compute_shell_deriv1(P, 0, M, N);
                const auto & buffers = eri[rank]->buffers();

                auto cP = aux->shell(P).ncenter();
                auto nP = aux->shell(P).nfunction();
                auto oP = aux->shell(P).function_index();

                std::fill(c, c + 3 * npair, 0.0);
                for (int b = 0; b < 9; b++) {
                    for (int p = 0; p < nP; p++) block_axpy(n, dp[p + oP], buffers[b] + p * n, c + b * npair);
                }
                for (size_t t = 0; t < ntarget; t++) {
                    for (int k = 0; k < 3; k++) {
                        G[(t * nsite + natom + cP) * 3 + k] += block_dot(n, Dblock + t * npair, c + k * npair);
                    }
                }
            }

            for (size_t t = 0; t < ntarget; t++) {
                double* Ga = G + t * nsite * 3;
                for (int k = 0; k < 3; k++) {
                    Ga[range.cP * 3 + k] += block_dot(n, Dblock + t * npair, c + (3 + k) * npair);
                    Ga[range.cQ * 3 + k] += block_dot(n, Dblock + t * npair, c + (6 + k) * npair);
                }
            }
        }
        for (size_t t = 0; t < ntarget; t++) {
            auto grad_on_diffuse = std::make_shared<Matrix>("Gradient on Embedded Diffuse Charges", naux_shell, 3);
            for (int thread = 0; thread < nthreads; thread++) {
                const double* G = G_temps[thread].data() + t * nsite * 3;
                C_DAXPY(natom * 3, 1.0, G, 1, grad_on_atoms[t]->pointer()[0], 1);
                C_DAXPY(naux_shell * 3, 1.0, G + natom * 3, 1, grad_on_diffuse->pointer()[0], 1);
            }
            grad_on_diffuse->axpy(s[t], nuclear_on_diffuses);
            grad_on_diffuses[t].push_back(grad_on_diffuse);
        }
    }

    // Per target: electronic part + s_t * density-independent part. The stored site gradients are those of
    // the last target.
    std::vector<std::map<std::string, SharedMatrix>> result(ntarget);
    for (size_t t = 0; t < ntarget; t++) {
        grad_on_atoms[t]->axpy(s[t], nuclear_on_atoms);
        grad_on_charges[t]->axpy(s[t], nuclear_on_charges);
        result[t]["GRADIENT"] = grad_on_atoms[t];
        if (ncharge > 0) result[t]["CHARGE GRADIENT"] = grad_on_charges[t];
        for (size_t i = 0; i < grad_on_diffuses[t].size(); i++)
            result[t]["DIFFUSE GRADIENT " + std::to_string(i)] = grad_on_diffuses[t][i];
    }
    gradient_on_charges_ = grad_on_charges.back();
    gradients_on_gaussians_ = grad_on_diffuses.back();
    return result;
}

double ExternalPotential::computeNuclearEnergy(std::shared_ptr<Molecule> mol) {
    double E = 0.0;
    // Get the number of atoms.
    auto natom = mol->natom();

    // Nucleus-charge interaction
    for (int A = 0; A < natom; A++) {
        auto Ax = mol->x(A);
        auto Ay = mol->y(A);
        auto Az = mol->z(A);
        auto Z = mol->Z(A);

        if (Z > 0) { // skip Ghost interaction
            for (size_t q = 0; const auto& [Q, Qx, Qy, Qz] : charges_) {
                auto charge_prod = Z * Q;
                auto dx = Ax - Qx;
                auto dy = Ay - Qy;
                auto dz = Az - Qz;
                auto R = sqrt(dx * dx + dy * dy + dz * dz);

                E += charge_prod / R;
            }
        }
    }

    // Make a vector of charge-coordinate pairs for the point nuclei.
    std::vector<std::pair<double, std::array<double, 3>>> Zxyz;
    for (int A = 0; A < natom; A++) {
        Zxyz.emplace_back(mol->Z(A), std::array{mol->x(A), mol->y(A), mol->z(A)});
    }

    auto zero = BasisSet::zero_ao_basis_set();
    // Nucleus-diffuse interaction
    for (const auto& [aux, d] : gaussians_) {

        auto V = std::make_shared<Matrix>("(Q|Z|0) Integrals", aux->nbf(), 1);

        auto fact = std::make_shared<IntegralFactory>(aux, zero, zero, zero);
        std::shared_ptr<PotentialInt> pot(static_cast<PotentialInt *>(fact->ao_potential().release()));
        pot->set_charge_field(Zxyz);
        pot->compute(V);

        E += C_DDOT(aux->nbf(), d->pointer(), 1, V->pointer()[0], 1);
    }

    return E;
}

double ExternalPotential::computeExternExternInteraction(std::shared_ptr<ExternalPotential> other_extern) {
    double E = 0.0;

    // this embedded point charge-other embedded point charge interaction
    for (const auto& [QA, QAx, QAy, QAz] : charges_) {
        for (const auto& [QB, QBx, QBy, QBz] : other_extern->charges_) {
            auto charge_prod = QA * QB;
            auto dx = QAx - QBx;
            auto dy = QAy - QBy;
            auto dz = QAz - QBz;
            auto R = sqrt(dx * dx + dy * dy + dz * dz);
            E += charge_prod / R;
        }
    }

    auto zero = BasisSet::zero_ao_basis_set();
    // this embedded diffuse charge-other embedded point charge interaction
    if (other_extern->charges_.size()) {
        // Make a vector of charge-coordinate pairs for the point charges in the
        // other `ExternalPotential` object.
        std::vector<std::pair<double, std::array<double, 3>>> Qxyz;
        for (const auto& [Q, x, y, z] : other_extern->charges_) {Qxyz.emplace_back(Q, std::array{x, y, z});}
        for (const auto& [aux, d] : gaussians_) {

            auto V = std::make_shared<Matrix>("(Q|Z|0) Integrals", aux->nbf(), 1);

            auto fact = std::make_shared<IntegralFactory>(aux, zero, zero, zero);
            std::shared_ptr<PotentialInt> pot(static_cast<PotentialInt *>(fact->ao_potential().release()));
            pot->set_charge_field(Qxyz);
            pot->compute(V);
       
            E += C_DDOT(aux->nbf(), d->pointer(), 1, V->pointer()[0], 1);
        }
    }

    // this embedded point charge-other embedded diffuse charge interaction
    if (charges_.size()) {
        // Make a vector of charge-coordinate pairs for the point charges in this
        // `ExternalPotential` object.
        std::vector<std::pair<double, std::array<double, 3>>> Qxyz;
        for (const auto& [Q, x, y, z] : charges_) {Qxyz.emplace_back(Q, std::array{x, y, z});}
        for (const auto& [aux, d] : other_extern->gaussians_) {
       
            auto V = std::make_shared<Matrix>("(Q|Z|0) Integrals", aux->nbf(), 1);
       
            auto fact = std::make_shared<IntegralFactory>(aux, zero, zero, zero);
            std::shared_ptr<PotentialInt> pot(static_cast<PotentialInt *>(fact->ao_potential().release()));
            pot->set_charge_field(Qxyz);
            pot->compute(V);
       
            E += C_DDOT(aux->nbf(), d->pointer(), 1, V->pointer()[0], 1);
        }
    }

    // this embedded diffuse charge-other embedded diffuse charge interaction
    for (const auto& [aux0, d0] : gaussians_) {
        auto dp0 = d0->pointer();

        for (const auto& [aux1, d1] : other_extern->gaussians_) {
            auto dp1 = d1->pointer();
        
            auto fact2 = std::make_shared<IntegralFactory>(aux0, zero, aux1, zero);
            std::shared_ptr<TwoBodyAOInt> eri(fact2->eri());

            for (int P = 0; P < aux0->nshell(); P++) {
                for (int Q = 0; Q < aux1->nshell(); Q++) {
                    eri->compute_shell(P, 0, Q, 0);
                    const auto *buffer = eri->buffer();

                    auto nP = aux0->shell(P).nfunction();
                    auto oP = aux0->shell(P).function_index();

                    auto nQ = aux1->shell(Q).nfunction();
                    auto oQ = aux1->shell(Q).function_index();

                    for (int p = 0, index = 0; p < nP; p++) {
                        for (int q = 0; q < nQ; q++, ++index) {
                                E += dp0[p + oP] * dp1[q + oQ] * buffer[index];
                        }
                    }
                }
            }
        }
    }

    return E;
}

ResponseSites::ResponseSites(const std::string& name, SharedMatrix sites, SharedMatrix response,
                             SharedVector potential)
    : name_(name), sites_(sites), response_(response), phi0_(potential) {
    if (sites_->nirrep() != 1 || sites_->ncol() != 3)
        throw PSIEXCEPTION("ResponseSites " + name_ + ": sites must be an N x 3 matrix.");
    const int nsite = sites_->nrow();
    const bool full = response_->nrow() == nsite && response_->ncol() == nsite && nsite != 1;
    const bool diagonal = response_->nrow() == nsite && response_->ncol() == 1;
    if (response_->nirrep() != 1 || !(full || diagonal))
        throw PSIEXCEPTION("ResponseSites " + name_ + ": response must be an N x N matrix or its diagonal (N x 1).");
    if (full) {
        double** Rp = response_->pointer();
        double largest = 0.0, asymmetry = 0.0;
        for (int s = 0; s < nsite; ++s)
            for (int t = 0; t < nsite; ++t) {
                largest = std::max(largest, std::fabs(Rp[s][t]));
                asymmetry = std::max(asymmetry, std::fabs(Rp[s][t] - Rp[t][s]));
            }
        if (asymmetry > 1.0e-10 * largest)
            throw PSIEXCEPTION("ResponseSites " + name_ + ": the response matrix is not symmetric.");
    }
    if (phi0_ && phi0_->dim() != nsite)
        throw PSIEXCEPTION("ResponseSites " + name_ + ": the static potential must have one value per site.");
}

SharedVector ResponseSites::fixed_potential(const Molecule& mol) const {
    const int nsite = sites_->nrow();
    auto phi = std::make_shared<Vector>("Fixed site potential", nsite);
    double** xyz = sites_->pointer();
    for (int s = 0; s < nsite; ++s) {
        double value = phi0_ ? phi0_->get(s) : 0.0;
        for (int A = 0; A < mol.natom(); ++A) {
            const double x = xyz[s][0] - mol.x(A), y = xyz[s][1] - mol.y(A), z = xyz[s][2] - mol.z(A);
            value += mol.Z(A) / std::sqrt(x * x + y * y + z * z);
        }
        phi->set(s, value);
    }
    return phi;
}

SharedMatrix ResponseSites::charges(const SharedMatrix& phi) const {
    const int nsite = sites_->nrow();
    const int m = phi->ncol();
    auto Q = std::make_shared<Matrix>("Site charges", nsite, m);
    if (nsite == 0 || m == 0) return Q;
    if (response_->ncol() == 1) {
        for (int s = 0; s < nsite; ++s)
            for (int k = 0; k < m; ++k) Q->set(s, k, -response_->get(s, 0) * phi->get(s, k));
    } else {
        Q->gemm(false, false, -1.0, response_, phi, 0.0);
    }
    return Q;
}

EnvironmentTerm ResponseSites::term(std::shared_ptr<BasisSet> basis) const {
    const ResponseSites self = *this;
    const int nsite = sites_->nrow();
    EnvironmentTerm term;
    term.name = name_;

    // phi0_s + sum_A Z_A / |r_s - R_A| at the geometry of the basis set.
    const SharedVector fixed = fixed_potential(*basis->molecule());

    term.potential = [self, basis, nsite, fixed](SharedMatrix D) {
        auto phi = site_potentials(basis, self.sites_, {D});
        for (int s = 0; s < nsite; ++s) phi->add(s, 0, fixed->get(s));
        auto q = self.charges(phi);
        double U = 0.0;
        for (int s = 0; s < nsite; ++s) U += 0.5 * q->get(s, 0) * phi->get(s, 0);
        auto V = site_potential_matrices(basis, self.sites_, q)[0];
        V->set_name(self.name_ + " potential");
        return std::make_pair(U, V);
    };

    term.kernel = [self, basis](SharedMatrix, const std::vector<SharedMatrix>& X) {
        return site_potential_matrices(basis, self.sites_, self.charges(site_potentials(basis, self.sites_, X)));
    };

    term.gradient = [self, basis, nsite, fixed](SharedMatrix D, const std::vector<SharedMatrix>& P,
                                                const std::vector<double>& s) {
        const int ntarget = P.size();
        if (s.size() != P.size()) throw PSIEXCEPTION("ResponseSites " + self.name_ + ": one norm per target density.");
        const Molecule& mol = *basis->molecule();

        // tr(D J_s) in column 0, tr(P_t J_s) in column 1 + t.
        std::vector<SharedMatrix> densities{D};
        densities.insert(densities.end(), P.begin(), P.end());
        auto traces = site_potentials(basis, self.sites_, densities);

        // phi[D], q = -R phi[D]; tr((P_t - s_t D) J_s) and q'_t = -R tr((P_t - s_t D) J).
        auto phi = std::make_shared<Matrix>("phi[D]", nsite, 1);
        for (int site = 0; site < nsite; ++site) phi->set(site, 0, fixed->get(site) + traces->get(site, 0));
        auto q = self.charges(phi)->get_column(0, 0);
        auto dphi = std::make_shared<Matrix>("Target site potentials", nsite, ntarget);
        for (int site = 0; site < nsite; ++site)
            for (int t = 0; t < ntarget; ++t)
                dphi->set(site, t, traces->get(site, 1 + t) - s[t] * traces->get(site, 0));
        auto qt = self.charges(dphi);

        // sum_s ( q'_ts tr(D dJ_s) + q_s tr(P_t dJ_s) ) on the atoms and on the sites.
        auto derivatives = site_potential_derivatives(basis, self.sites_, D, P, q, qt);

        // sum_s (s_t q_s + q'_ts) d/dR sum_A Z_A / |r_s - R_A| on the atoms and on the sites.
        std::vector<std::vector<double>> weights(ntarget, std::vector<double>(nsite));
        std::vector<double**> on_atoms(ntarget), on_sites(ntarget);
        for (int t = 0; t < ntarget; ++t) {
            for (int site = 0; site < nsite; ++site) weights[t][site] = s[t] * q->get(site) + qt->get(site, t);
            on_atoms[t] = derivatives.atoms[t]->pointer();
            on_sites[t] = derivatives.sites[t]->pointer();
        }
        if (nsite > 0) add_nucleus_site_gradient(mol, nsite, self.sites_->pointer()[0], weights, on_atoms, on_sites);

        std::vector<std::map<std::string, SharedMatrix>> result(ntarget);
        for (int t = 0; t < ntarget; ++t) {
            derivatives.atoms[t]->set_name(self.name_ + " Gradient");
            result[t]["GRADIENT"] = derivatives.atoms[t];
            result[t]["SITE GRADIENT"] = derivatives.sites[t];
            // Potential of the target on the sites: s_t (phi0_s + sum_A Z_A / |r_s - R_A|) + tr(P_t J_s).
            auto target_phi = std::make_shared<Matrix>("SITE POTENTIAL", nsite, 1);
            for (int site = 0; site < nsite; ++site)
                target_phi->set(site, 0, s[t] * fixed->get(site) + traces->get(site, 1 + t));
            result[t]["SITE POTENTIAL"] = target_phi;
        }
        return result;
    };

    return term;
}

}  // namespace psi
