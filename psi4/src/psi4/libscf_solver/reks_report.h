/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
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

#pragma once

#include "reks_report_level.h"
#include "reks_si_types.h"
#include "reks_arch.h"
#include "reks_cassette.h"

#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace report {

/// Lowest-energy microstates listed in the run report; the full list needs level 3.
inline constexpr int kMicrostateReportRows = 15;

/// Largest SI matrix printed in the run report; wider ones need level 4. An nsi x nsi
/// matrix costs ceil(nsi/kSIBlockColumns) * (nsi+1) lines.
inline constexpr int kSIMatrixReportDim = 150;

/// Largest TRAH Hessian block (joint, and the raw XC act-act block) printed at level 4.
inline constexpr int kTrahHessianReportDim = 25;

/// REKS input templates for the Python API and the PSithon (.dat) front-ends.
std::string input_usage_examples();

/// Print detail to outfile in a framed banner, then throw PsiException; never
/// returns. show_usage appends input_usage_examples(); set false when the fix is
/// unrelated to the active space / config pool (symmetry, scalar option ranges).
[[noreturn]] void input_error(const std::string& detail, bool show_usage = true);

/// Consume the next table tag "[tagN]" and advance the counter.
std::string next_table_tag();

/// Append printf-formatted text to buf, sized to the formatted length (never truncated).
void append_printf(std::string& buf, const char* fmt, ...);

/// Restart the table-tag counter at 1.
void reset_table_tags();

/// Letter for active-orbital index p (0-based): 'a' + p. Uniform across variants.
std::string orbital_label(int p);

/// Determinant string for global microstate L (catalog then runtime extras),
/// e.g. "|a,b_|". Returns "" when L is outside [0, n_total_microstates).
std::string microstate_label(const studio::Cassette& sa_cassette, int L);

/// Catalog SI config display name for global config index K, else "cfg<K>".
std::string si_config_name(const studio::Cassette& cassette, int K);
std::string si_config_name(const studio::Catalog& catalog, int K);

/// Compound method label "<K>SI-<L>SA-REKS(N,M)", e.g. "18SI-3SA-REKS(4,4)".
/// n_si = SI cassette dimension; n_sa = SA cassette configs + runtime extra
/// determinants (extras carry an SA weight and count as SA states).
/// Drops the SI prefix when n_si == 0 or n_si == n_sa.
std::string method_label(const studio::Cassette& sa_cassette, int n_si);

/// Multiplicity name for total spin given as 2S (mult = 2S + 1): "singlet",
/// "triplet", ...; "2S+1=<mult>" beyond the named range.
std::string spin_name(int spin2);

/// State-label letter of an even 2S: S, T, Q, Sp, N, U, Tr for 2S = 0, 2, ..., 12.
std::string state_letter(int spin2);

/// Label of root k of a cassette of spin 2S: S{k} for singlets, X{k+1} otherwise
/// (T1 = lowest triplet).
std::string state_label(int spin2, int k);

/// Label "<state_label(I)> -> <state_label(J)>" of the state pair (I, J), e.g. "S0 -> S1".
std::string pair_label(int spin2, int I, int J);

/// Spin tag "2S=<2S> (<Multiplicity>)", multiplicity name capitalized,
/// e.g. "2S=2 (Triplet)".
std::string spin_tag(int spin2);

/// Adiabatic SI eigenstate energies (S0..S_{n-1}), one per physical state.
/// No-op when sir.n_physical < 1.
void print_adiabatic_energies(const reks::SIResult& sir);

/// S0 -> Si excitation energies (Ha + eV). No-op when sir.n_physical < 2.
void print_excitation_energies(const reks::SIResult& sir);

/// Effective Heisenberg coupling between neighbouring spin manifolds S_lo, S_hi = S_lo + 1,
/// H = -2J sum S_i . S_j (J > 0 ferromagnetic), from the Lande interval rule
///   E(S) - E(S-1) = -2 J S   ->   J = (E(S_lo) - E(S_hi)) / (2 S_hi).
/// Exact for two centres or equal pair couplings; with more centres each J is the
/// effective coupling of its own pair of manifolds.
struct HeisenbergCoupling {
    int spin2_lo = 0;
    int spin2_hi = 0;
    double e_lo = 0.0;  ///< lowest energy of manifold S_lo
    double e_hi = 0.0;  ///< lowest energy of manifold S_hi
    double J = 0.0;     ///< Eh
};

/// Couplings of every neighbouring pair (2S_hi = 2S_lo + 2) of the manifolds given by
/// spin2 (ascending, distinct) and their lowest energies e_min; pairs with a gap in S
/// are skipped.
std::vector<HeisenbergCoupling> heisenberg(const std::vector<int>& spin2,
                                           const std::vector<double>& e_min);

/// Table of the couplings in Eh and cm^-1 (reports(2)), naming the psivars j_name and
/// spins_name. No-op when couplings is empty.
void print_heisenberg(const std::vector<HeisenbergCoupling>& couplings, const std::string& j_name,
                      const std::string& spins_name);

/// First-order topography of a conical intersection between states A (lower) and B
/// (upper); Fdez. Galvan, I. et al. Phys. Chem. Chem. Phys. 2022, 24, 1638, Eqs. 1-9;
/// P: Fdez. Galvan, I. et al. J. Chem. Theory Comput. 2016, 12, 3636; B in the astroid
/// form of OpenMolcas ci_summary.F90. Cartesian, Eh/bohr:
///   g = (G_B - G_A)/2,  h = (E_B - E_A) d_AB,  s = (G_A + G_B)/2
///   tan 2phi = 2 g.h / (g.g - h.h),  g~ = g cos phi + h sin phi,  h~ = -g sin phi + h cos phi
///   x = g~/|g~|, y = h~/|h~|, s_x = s.x, s_y = s.y
///   delta_gh = sqrt((|g~|^2 + |h~|^2)/2),  Delta_gh = (|g~|^2 - |h~|^2)/(|g~|^2 + |h~|^2)
///   sigma = sqrt(s_x^2 + s_y^2)/delta_gh,  theta_s = atan2(|s_y|, |s_x|)
///   P = sigma^2/(1 - Delta^2) (1 - Delta cos 2theta_s)
///   B = (sigma/(2 Delta))^(2/3) [((1+Delta) cos^2 theta_s)^(1/3) + ((1-Delta) sin^2 theta_s)^(1/3)]
/// d -> -d flips phi, h~ and s_y; every other value is invariant.
struct CITopography {
    double norm_g = 0.0;    ///< |g~|
    double norm_h = 0.0;    ///< |h~|
    double phi = 0.0;       ///< g-h rotation angle (rad)
    double s_x = 0.0;
    double s_y = 0.0;
    double pitch = 0.0;     ///< delta_gh
    double asym = 0.0;      ///< Delta_gh in [0, 1]
    double tilt = 0.0;      ///< sigma
    double heading = 0.0;   ///< theta_s in [0, pi/2] (rad)
    double P = 0.0;         ///< < 1 peaked, > 1 sloped; +inf at Delta_gh = 1
    double B = 0.0;         ///< < 1 bifurcating, > 1 single path; +inf at Delta_gh = 0
    double dE = 0.0;        ///< E_B - E_A
    std::vector<double> g_rot;  ///< g~, 3N
    std::vector<double> h_rot;  ///< h~, 3N

    /// The 12 scalars in the order of the "SSR CI TOPOGRAPHY" psivar.
    std::vector<double> row() const;
};

/// Topography from the 3N-vectors G_A, G_B (Eh/bohr), d_AB = <A|nabla B> (1/bohr) and
/// E_A <= E_B. |h~| = 0 leaves y undefined: s_y = 0 and P = +inf. g = h = 0 leaves
/// every direction-dependent value NaN.
CITopography ci_topography(const std::vector<double>& G_A, const std::vector<double>& G_B,
                           const std::vector<double>& d_AB, double E_A, double E_B);

/// Table of one pair's topography (reports(2)): roots A < B by energy, the psivar
/// names, and a warning when E_B - E_A exceeds 1e-3 Eh. Non-finite cells print "inf" / "-".
void print_ci_topography(const CITopography& t, const std::string& pair_label, int root_A,
                         int root_B, const std::string& topo_name, const std::string& g_name,
                         const std::string& h_name);

/// Microstate energies sorted ascending. E_L is the global microstate energy
/// array (indexed by global L); the k-th row reads E_L[studio_L_indices[k]].
/// Level 2 lists the kMicrostateReportRows lowest and counts the rest, level 3 lists
/// the whole pool.
void print_microstate_energies(const studio::Cassette&      sa_cassette,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_L);

/// Joint Lagrangian eps_pq + (pq|st) table over canonical orbital pairs.
/// ERI cells render as "-" placeholders when pair_eris is empty or its active
/// count differs from cassette.n_active_orbitals() (the eps_pq column always prints).
void print_lagrangian_eri_table(const studio::Cassette&               cassette,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris);

/// Static masthead: title, method line, authors, institution.
void print_studio_banner();

/// "REKS Studio Setup": variant (N,M,scheme,spin), active space + core, active
/// MO indices. `spin` is the total spin S; `n_core` the doubly-occupied core.
void print_studio_setup(const studio::Cassette& sa, int spin, int n_core,
                        const std::vector<int>& active_mo_indices);

/// "REKS Sector Map": one line per run sector with its 2S, SA config count
/// ("SA-empty" for 0), SI cassette count ("-" for 0), and FON generations.
/// All vectors are indexed by run sector ordinal.
void print_sector_map(const std::vector<int>& sector_2S,
                      const std::vector<int>& sa_counts,
                      const std::vector<int>& si_counts,
                      const std::vector<int>& n_generations);

/// "Pairing schemes": each scheme's geminal orbital pairs followed by the
/// canonical GVB(2,2) wavefunction legend. `show_triplet` adds the ms=0 triplet
/// geminal Psi_To legend.
void print_pairing_schemes(const studio::Cassette& sa, bool show_triplet);

/// "SA pool": the K|config|weight|definition table over the SCF pool, runtime
/// extra determinants as inline rows, weight sum, and the E[SA-REKS] equation.
void print_sa_pool(const studio::Cassette& sa_cassette);

/// "=> SA-REKS Energy Decomposition <=": one row per config (and per runtime extra
/// determinant) with weight, E(config) = sum_L C_L^{K} E_L, and w * E(config);
/// the contributions sum to E[SA-REKS] = e_sa. `e_config` is parallel to
/// sa_cassette.K_indices, `e_extra` parallel to the extra determinants. When e_pen
/// is nonzero, appends the IPR-penalty / Total-Energy reconciliation rows.
void print_sa_energy_decomposition(const studio::Cassette&    sa_cassette,
                                   const std::vector<double>& e_config,
                                   const std::vector<double>& e_extra,
                                   double e_sa, double e_pen);

/// "SI pool": per SI cassette, a header (index, pool dim, method label via the
/// cassette's OWN dim) and its K|config|definition table. A cassette whose config
/// set equals the SA pool is skipped; the whole section is suppressed when no
/// genuine SI cassette remains. `sector_2S` (indexed by run sector) tags each
/// cassette header with its 2S and multiplicity in multi-sector runs.
void print_si_pool(const std::vector<studio::Cassette>& si_cassettes,
                   const studio::Cassette& sa_cassette,
                   const std::vector<int>& sector_2S);

/// Print (nsi x nsi) row-major matrix `M`. When K_indices.size() == nsi, row/col
/// labels are si_config_name(cassette, K_indices[i]); otherwise (including the
/// empty default) labels are si_config_name(cassette, i) for i in [0..nsi).
/// Reports from level 2, or from level 4 when nsi exceeds kSIMatrixReportDim; below
/// the level it needs, a wide matrix leaves one line naming the level that shows it.
void print_si_matrix(const studio::Cassette&      cassette,
                     const char*                title,
                     const std::vector<double>& M,
                     int                        nsi,
                     const std::vector<int>&    K_indices = {});

/// Same table for a matrix kept by its blocks; entries outside a block print as zero.
void print_si_matrix(const studio::Cassette&   cassette,
                     const char*             title,
                     const BlockedMatrix&    M,
                     int                     nsi,
                     const std::vector<int>& K_indices = {});

}  // namespace report
}  // namespace reks
}  // namespace psi
