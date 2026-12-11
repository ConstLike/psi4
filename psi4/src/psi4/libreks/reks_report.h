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

#ifndef REKS_REPORT_H
#define REKS_REPORT_H

#include "reks_report_level.h"
#include "reks_si_types.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_convergence.h"
#include "reks_reel.h"

#include "psi4/libmints/typedefs.h"

#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace psi {
class JK;
class Wavefunction;
namespace reks {
namespace heff {
struct HeffResult;
}
namespace report {

/// Largest TRAH Hessian block (joint, and the raw XC act-act block) printed at level 4.
inline constexpr int kTrahHessianReportDim = 25;

/// Largest active space whose run-report lists print in full. Above it the SI pool lists a few
/// configs per type, the pairing schemes list the first kSchemesListed, "..." and the last, and
/// the post-SCF FON occupation table moves to level 3.
inline constexpr int kFullListMaxActive = 6;
inline constexpr size_t kSchemesListed = 4;

/// Const snapshot of the SCF state behind one report call.
struct ReportFrame {
    const studio::Catalog&  catalog;
    const studio::Cassette& sa_cassette;
    const studio::Reel&     reel;
    const std::vector<int>& active;      ///< active MO indices (absolute, 0-based)
    int                     Ncore;
    int                     nmo;         ///< irrep 0 (REKS is C1)
    SharedMatrix            Ca;          ///< SCF MO coefficients; reel.Ca_fock_transform is the Fock-basis set
    SharedVector            epsilon;     ///< orbital energies, may be null
    std::string             irrep;       ///< irrep label of irrep 0
};

/// Block a wavefunction variable is qualified by: an SI cassette or a run spin sector.
enum class PsivarBlock { Cassette, SpinSector };

/// Qualifier " (IN CASSETTE k)" (index = SI cassette k) or " (IN SPIN SECTOR 2S)" (index = 2S of the sector)
/// of wavefunction variable names.
std::string psivar_qualifier(PsivarBlock block, int index);

/// FON array variable name of FON generation gen in the spin sector 2S = spin2:
/// "<label> <fon_array_name(gen)> (IN SPIN SECTOR 2S)".
std::string fon_psivar_name(const std::string& label, int gen, int spin2);

/// Sets the array variable name(q) and, when alias, also name("") (the unqualified name belongs to cassette 0 /
/// the lowest run sector). name maps a qualifier to the full variable name.
void set_qualified_array(Wavefunction& wfn, const std::function<std::string(const std::string&)>& name,
                         const std::string& q, bool alias, SharedMatrix M);

/// Scalar twin of set_qualified_array: the scalar variable name(q) and, when alias, name("").
void set_qualified_scalar(Wavefunction& wfn, const std::function<std::string(const std::string&)>& name,
                          const std::string& q, bool alias, double v);

/// set_qualified_array with name(x) = stem + x.
void set_qualified_array(Wavefunction& wfn, const std::string& stem, const std::string& q, bool alias,
                         SharedMatrix M);

/// set_qualified_scalar with name(x) = stem + x.
void set_qualified_scalar(Wavefunction& wfn, const std::string& stem, const std::string& q, bool alias, double v);

/// "SSR ROOT I<x> <what>" with x a cassette qualifier or "".
std::string ssr_root(int I, const std::string& x, const std::string& what);

/// "SSR ROOT I<x> -> ROOT J<x> <what>" with x a cassette qualifier or "".
std::string ssr_pair(int I, int J, const std::string& x, const std::string& what);

/// rank[mo] = position of mo when all nmo MOs of irrep 0 are sorted by (epsilon, mo) ascending.
std::vector<int> mo_energy_rank(const SharedVector& epsilon, int nmo);

/// "<rank + 1><irrep>" of an MO of 0-based energy rank.
std::string mo_rank_label(int rank, const std::string& irrep);

/// Energy-rank label ("5A", "10A", ...) of each active slot k = 0..active.size()-1.
std::vector<std::string> active_orbital_labels(const ReportFrame& frame);

/// MO labels "<energy rank><irrep>" of every MO, active MOs with their letter: "8A(b)".
std::vector<std::string> mo_labels(const ReportFrame& frame);

/// Track E_SA across iterations: update trace.last_computed_dE, flag sign-flip oscillations.
/// No-op for fewer than two SA microstates or before the microstate energies exist.
void print_sa_diagnostics(const ReportFrame& frame, int iteration, ConvergenceTrace& trace);

/// One-line per-iter diagnostic: "[REKS] iter=.. E_SA=.. dE=.." + FON + Fock gaps.
void print_iteration_diagnostics(const ReportFrame& frame, int iteration, ConvergenceTrace& trace);

/// "[E_MICRO]" and "[C_MICRO]" lines (E_L, C_L of every SA microstate) and the "[FON]" line
/// (the FON tuple of every cell of each FON block).
void print_microstate_trace(const studio::Cassette& sa_cassette, const studio::Reel& reel,
                            const std::vector<studio::FonBlock>& blocks, int iteration);

/// Level-shift trace window: the last 4 core, every active and the first 4 virtual MO indices.
struct OrbitalWindow {
    std::vector<int> mo;
    int n_core = 0;
    int first_virt = 0;
};

OrbitalWindow level_shift_window(int n_core, const std::vector<int>& active, int nmo);

/// "[LEVEL_SHIFT] iter=<iteration> <stage> core[i]=v act[i]=v virt[i]=v", v = values[i * stride].
void print_window_values(const OrbitalWindow& window, int iteration, const char* stage, const double* values,
                         int stride = 1);

/// "[LEVEL_SHIFT] iter=<iteration> <title>" and U[i][j] over the window (rows = old MO, cols = new MO).
void print_window_overlap(const OrbitalWindow& window, int iteration, const char* title, double** U);

/// Per-active-orbital occupations plus orbital energies and the geminal pair partitioning of
/// every scheme the cassette spans. One FON row per (active generation, scheme) the cassette
/// populates, labelled by its FON channel. Reports from level 2; no-op without epsilon.
void print_fon_table(const ReportFrame& frame, const studio::Cassette& cassette);

/// Per-active-orbital FONs of pairing scheme `scheme` in generation gen: the cells `cells` of `layer` in their order,
/// a geminal read at its first cell there (occupation, 2 - h for a hole geminal); a doublet orbital o of the scheme
/// holds 2 f_sa[o]; every other orbital NaN.
std::vector<double> scheme_orbital_fons(const studio::Cassette& cass, const studio::FonFamilies& fam,
                                        const std::vector<studio::GeminalFON>& layer, int gen,
                                        const std::vector<int>& cells, int scheme, const std::vector<double>& f_sa,
                                        int n_active);

/// FON, META and ROOT SIGNS columns of the FON cells `cells` of generation gen of `layer` (column k: cell cells[k],
/// slot g, width w):
///   fon[r][k] = n[r] (r < w - 1),  meta[.][k] = [scheme, orb_0 .. orb_{w-1}, family root],  sign[r][k] = s[r] (r < w);
/// rows past a cell's width pad -1 (fon, meta) and 0 (sign).
void fill_fon_columns(const studio::Cassette& cass, const studio::FonFamilies& fam,
                      const std::vector<studio::GeminalFON>& layer, int gen, const std::vector<int>& cells,
                      Matrix& fon, Matrix& meta, Matrix& sign);

/// MO-consistency block: Ca vs reel.Ca_fock_transform in a window around the active orbitals.
void print_mo_consistency(const ReportFrame& frame);

/// Pre-diagonalization SI Hamiltonian and overlap matrices of `cassette`.
void print_si_hamiltonian_overlap(const ReportFrame& frame, const studio::Cassette& cassette,
                                  const reks::SIResult& sir);

/// Per-pool memory footprint: the reel arrays, the named matrices `wfn_rows` (one row each,
/// in order) and the densities / results held by `jk` (may be null); `tag` is appended to the
/// header, nso = AO basis dimension.
void print_memory_footprint(const std::string& tag, const ReportFrame& frame, int nso,
                            const std::vector<std::pair<const char*, SharedMatrix>>& wfn_rows,
                            const JK* jk);

/// Consume the next table tag "[tagN]" and advance the counter.
std::string next_table_tag();

/// Append printf-formatted text to buf, sized to the formatted length (never truncated).
void append_printf(std::string& buf, const char* fmt, ...);

/// Restart the table-tag counter at 1.
void reset_table_tags();

/// Letter for active-orbital index p (0-based): 'a' + p. Uniform across variants.
std::string orbital_label(int p);

/// "o1,o2,..." with label(p) of each orbital p in s.
std::string orbital_list(studio::IntSpan s, const std::function<std::string(int)>& label = orbital_label);

/// Appends " & (o1,o2,...)" with label(p) of the doublet orbitals; nothing when there are none.
void append_doublet_label(std::string& out, studio::IntSpan dbl,
                          const std::function<std::string(int)>& label = orbital_label);

/// Determinant string for global microstate L (catalog then runtime extras),
/// e.g. "|a,b_|". Returns "" when L is outside [0, n_total_microstates).
std::string microstate_label(const studio::Cassette& sa_cassette, int L);

/// Catalog SI config display name for global config index K, else "cfg<K>".
std::string si_config_name(const studio::Cassette& cassette, int K);
std::string si_config_name(const studio::Catalog& catalog, int K);

/// Leading configurations of a state, "; "-joined: for each position j of `order` the config
/// K = c.K_indices[j] as "name(100 w[j])", followed, when its catalog definition names them, by
/// its orbital transitions relative to Phi_0 in every pair (spin 2S = spin2). Active orbital p is
/// MO active_mo_indices[p] (0-based), printed 1-based with irrep "A" and its active letter:
///   Phi_1, Phi_To/Tp/Tm -> "8A(b)->10A(d)",  Phi_2 -> "8A(b),8A(b)->10A(d),10A(d)".
std::string leading_configs_text(const studio::Cassette& c, const std::vector<int>& order, const double* w,
                                 int spin2, const std::vector<int>& active_mo_indices);

/// Compound method label "<k>SI-<l>SA-REKS(N_e,N_o)", e.g. "18SI-3SA-REKS(4,4)", with
/// N_e active electrons in N_o active orbitals. k = n_si, the SI cassette dimension;
/// l = SA cassette configs + runtime extra determinants (extras carry an SA weight).
/// Drops the SI prefix when n_si == 0.
std::string method_label(const studio::Cassette& sa_cassette, int n_si);

/// Multiplicity name for total spin given as 2S (mult = 2S + 1): "singlet",
/// "triplet", ...; "2S+1=<mult>" beyond the named range.
std::string spin_name(int spin2);

/// State-label letter of 2S: S, D, T, Qa, Q, Sx, Sp, Oc, N, De, U, Du, Tr for 2S = 0..12.
std::string state_letter(int spin2);

/// Label number of root 0 of a cassette of spin 2S: 0 in the lowest manifold (S0, D0),
/// 1 above it (T1 = lowest triplet).
inline int state_first_index(int spin2) { return spin2 < 2 ? 0 : 1; }

/// Label of root k of a cassette of spin 2S: letter + (k + state_first_index).
std::string state_label(int spin2, int k);

/// Label "<state_label(I)>-><state_label(J)>" of the directed state pair (I, J), e.g. "S0->S1".
std::string pair_label(int spin2, int I, int J);

/// Label "<state_label(I)>/<state_label(J)>" of a symmetric pair quantity (NAC, CI
/// topography, fragment coupling), e.g. "S0/S1".
std::string nac_label(int spin2, int I, int J);

/// Spin 2S of every SI cassette of the run, indexed by canonical cassette index; read by the
/// cassette forms of state_label / pair_label / nac_label.
void set_cassette_spins(const std::vector<int>& spin2_of_cassette);

/// Unique label of root k of SI cassette `cassette` (spin 2S): state_label(spin2, k) when
/// the cassette is the first (lowest canonical index) of its spin, or when cassette < 0 or
/// set_cassette_spins has not covered it; otherwise that label followed by "[cassette]",
/// e.g. "S0[1]".
std::string state_label(int spin2, int k, int cassette);

/// "<state_label(I, cassette)>-><state_label(J, cassette)>", e.g. "S0[1]->S1[1]".
std::string pair_label(int spin2, int I, int J, int cassette);

/// "<state_label(I, cassette)>/<state_label(J, cassette)>", e.g. "S0[1]/S1[1]".
std::string nac_label(int spin2, int I, int J, int cassette);

/// Pairs I < J < n_print in row-major order: row[t] = si_pair_index(I, J, n_rep) and
/// head[t] = pair_label(spin2, I, J, cassette).
void pair_columns(int spin2, int n_print, int n_rep, std::vector<int>& row,
                  std::vector<std::string>& head, int cassette = -1);

/// Spin tag "2S=<2S> (<multiplicity>)", e.g. "2S=2 (triplet)".
std::string spin_tag(int spin2);

/// Title suffix ", cassette K" of a subsection inside cassette K's block; empty when the
/// run has one SI cassette (n_cassettes <= 1).
std::string cassette_suffix(int K, int n_cassettes);

/// Leading configurations of a state of weights w[0..n) (fractions): the indices j by
/// decreasing |w_j| (ties by index), the first `count` of |w_j| >= floor, then every further
/// one of |w_j| > cut.
std::vector<int> leading_configurations(const double* w, int n, int count, double floor, double cut);

/// Legend text of that selection with floor and cut in %: "the <count> largest |w_j| >= <floor> %,
/// then every further |w_j| > <cut> %".
std::string leading_rule_text(int count, double floor_pct, double cut_pct);

/// Rewrite every number token that reads as a negative zero, "-0", "-0.000", "-0.00e+00",
/// into the same token with a blank in place of the sign (width kept). A token starts at a
/// '-' not preceded by a letter, digit, '_' or '.'; digits other than 0 keep the sign.
void strip_negative_zeros(std::string& text);

/// Writes a finished table buffer to outfile, "-0.0..0" values without their sign.
void print_text(std::string& buf);

/// Append `text` to buf as a legend: one output line per '\n'-separated line of text, each
/// indented by six spaces; no automatic wrapping.
void append_legend(std::string& buf, const std::string& text);

/// Append a key/value line "      key<pad to 22>value" to buf; each further '\n'-separated
/// line of value continues indented to the value column (28).
void append_key_value(std::string& buf, const std::string& key, const std::string& value);

/// Subsection header "   => title <=" between blank lines.
void append_subsection(std::string& buf, const std::string& title);

/// Rule of `width` dashes at the table indent, newline-terminated.
std::string table_rule(int width);

/// table_rule as wide as the widest line of `lines` (newline-separated table lines at the
/// six-space table indent; trailing blanks not counted).
std::string fitted_rule(const std::string& lines);

/// row(I, J) for every pair I < J < n, grouped by I; a blank line between groups.
void append_pair_rows(std::string& buf, int n, const std::function<void(int, int)>& row);

/// Rows x columns table: a header line (corner, then the column heads right-aligned), a
/// rule, the rows (label, values %.6f, NaN as "-", negative zeros unsigned), a rule; rules as
/// wide as the widest line. Label column max(10, widest corner/row label + 2), value columns
/// max(12, widest column head + 2). With group (one id per row), a blank line separates
/// rows whose ids differ, as append_pair_rows separates the pairs of one I.
void append_value_table(std::string& buf, const std::string& corner,
                        const std::vector<std::string>& rows, const std::vector<std::string>& cols,
                        const std::function<double(int, int)>& value,
                        const std::vector<int>& group = {});

/// "Hamiltonian" subsection of SI cassette K (n_cassettes SI cassettes in the run): key/value
/// lines of the dimensions (configurations, microstates, matrix elements), the largest
/// |V_ij| = |H_ij - S_ij (H_ii + H_jj)/2| over pairs with |S_ij| > 0.99 when there is one;
/// from REKS_REPORT_LEVEL 3 also the catalog counters of sir.stats (terms, reuse).
/// print_si_eigenproblem continues the list and closes the subsection.
void print_si_hamiltonian(const reks::SIResult& sir, const studio::Cassette& cassette, int K = 0,
                          int n_cassettes = 1);

/// Closing lines of the "Hamiltonian" subsection: the Overlap / Eigenproblem /
/// Regularization / Ghost states / Independent states lines on the grid of
/// print_si_hamiltonian, from REKS_REPORT_LEVEL 3 the off-diagonal channel table and its legend.
/// A Spectral cassette (heff non-null) takes the ghost and physical counts of its SI solve from heff and adds the
/// H_eff window line.
void print_si_eigenproblem(const reks::SIResult& sir, const heff::HeffResult* heff = nullptr);

/// Energy reference of the Adiabatic states tables: the lowest root of the first typed SI
/// cassette (canonical index K, spin 2S, energy E); n_cassettes = SI cassettes of the run.
struct EnergyReference {
    int K = 0;
    int spin2 = 0;
    double E = 0.0;
    int n_cassettes = 1;
};

/// "Adiabatic states" of SI cassette K (spin 2S), one row per reported state: label, E,
/// E - ref.E, leading configurations by weight w_j = c_j (S c)_j (leading_configurations,
/// rule in the legend), each with its config_transition over active_mo_indices.
/// A cassette other than ref.K opens with the reference row, labelled "ref". Labels are the
/// cassette forms of state_label. Under the table: the w_j legend, then a grid of every pair
/// of configurations listed in one row with |S_ij| / sqrt(S_ii S_jj) > 0.5.
/// w = si::state_weights(sir).
void print_adiabatic_states(const reks::SIResult& sir, const std::vector<double>& w,
                            const studio::Cassette& cassette, int K, int spin2,
                            const EnergyReference& ref, const std::vector<int>& active_mo_indices);

/// Lowest SI root of one spin manifold over all its cassettes: energy E, found in
/// cassette K; E_config = lowest configuration energy (min H_ii / S_ii) of cassette K.
struct SpinManifoldLow {
    int spin2 = 0;
    int K = 0;
    double E = 0.0;
    double E_config = 0.0;
};

/// Effective Heisenberg coupling between neighbouring spin manifolds S_lo, S_hi = S_lo + 1,
/// H = -2J sum S_i . S_j (J > 0 ferromagnetic), from the Lande interval rule
///   E(S) - E(S-1) = -2 J S   ->   J = (E(S_lo) - E(S_hi)) / (2 S_hi).
/// Exact for two centres or equal pair couplings; with more centres each J is the
/// effective coupling of its own pair of manifolds.
struct HeisenbergCoupling {
    SpinManifoldLow lo;
    SpinManifoldLow hi;
    double J = 0.0;  ///< Eh
};

/// Couplings of every neighbouring pair (2S_hi = 2S_lo + 2) of the manifolds `lows`
/// (ascending, distinct 2S); pairs with a gap in S are skipped.
std::vector<HeisenbergCoupling> heisenberg(const std::vector<SpinManifoldLow>& lows);

/// "Spin-state energetics": one row per pair of consecutive manifolds of `lows` ("S/T") with
/// the two lowest states, their energies, their gap in eV, J and the SI lowering
/// E_config - E of each state in eV; one line per spin gap; with two or more couplings a
/// line of the ratios J(k)/J(0). No-op for fewer than two manifolds.
void print_spin_state_energetics(const std::vector<SpinManifoldLow>& lows,
                                 const std::vector<HeisenbergCoupling>& couplings);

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

    /// The 12 scalars in the order of the "SSR ROOT i -> ROOT j CONICAL INTERSECTION TOPOGRAPHY" psivar.
    std::vector<double> row() const;
};

/// Topography from the 3N-vectors G_A, G_B (Eh/bohr), d_AB = <A|nabla B> (1/bohr) and
/// E_A <= E_B. |h~| = 0 leaves y undefined: s_y = 0 and P = +inf. g = h = 0 leaves
/// every direction-dependent value NaN.
CITopography ci_topography(const std::vector<double>& G_A, const std::vector<double>& G_B,
                           const std::vector<double>& d_AB, double E_A, double E_B);

/// Topography of one pair of cassette `cassette`, states A < B by energy
/// (labels label_A, label_B): the table when E_B - E_A <= gap (Eh, REKS_CI_TOPOGRAPHY_GAP),
/// one line otherwise. Non-finite cells print "inf" / "-".
void print_ci_topography(const CITopography& t, const std::string& label_A,
                         const std::string& label_B, int cassette, double gap);

/// Microstate energies sorted ascending. E_L is the global microstate energy
/// array (indexed by global L); the k-th row reads E_L[studio_L_indices[k]].
/// Lists the whole pool.
void print_microstate_energies(const studio::Cassette&      sa_cassette,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_L);

/// Joint Lagrangian eps_pq + (pq|st) table over canonical orbital pairs.
/// ERI cells render as "-" placeholders when pair_eris is empty or its active
/// count differs from cassette.n_active_orbitals() (the eps_pq column always prints).
void print_lagrangian_eri_table(const studio::Cassette&               cassette,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris);

/// Banner of the REKS output: a blank line, a rule of 73 '=' at indent 3, a blank line,
/// each of `lines` centred on the rule ("" = blank line), a blank line, the rule.
std::string banner_text(const std::vector<std::string>& lines);

/// Static masthead (banner_text): title, method line, authors, institution.
void print_studio_banner();

/// "REKS Studio setup": variant (N,M,spin), active space + core, active MO indices, then
/// one line per (key, value) of `solver` (orbital and FON solvers, XC evaluation).
/// `spin` is 2S of the SA sector; `n_core` the number of doubly-occupied core orbitals.
void print_studio_setup(const studio::Cassette& sa, int spin, int n_core,
                        const std::vector<int>& active_mo_indices,
                        const std::vector<std::pair<std::string, std::string>>& solver);

/// "Pairing schemes": each scheme's geminals with all their orbitals, followed by the
/// geminal definitions of every width present: GVB(2,2) Phi_0/1/2, width K >= 3
/// Phi_S0 .. Phi_S(2C) over the C = K(K-1)/2 orbital pairs. `show_triplet` adds the
/// triplet geminals (Phi_Tp/To/Tm for width 2, Phi_Tko for width K >= 3).
void print_pairing_schemes(const studio::Cassette& sa, bool show_triplet);

/// "SA pool": the Cat|config|weight|definition table over the SCF pool, runtime
/// extra determinants as inline rows, weight sum, the E[SA-REKS] equation, and a legend
/// (Cat, A[...]).
void print_sa_pool(const studio::Cassette& sa_cassette);

/// "=> SA-REKS energy decomposition <=": one row per config (and per runtime extra
/// determinant) with weight, E(config) = sum_L C_L^{K} E_L, and w * E(config);
/// the contributions sum to E[SA-REKS] = e_sa. `e_config` is parallel to
/// sa_cassette.K_indices, `e_extra` parallel to the extra determinants.
void print_sa_energy_decomposition(const studio::Cassette&    sa_cassette,
                                   const std::vector<double>& e_config,
                                   const std::vector<double>& e_extra,
                                   double e_sa);

/// "SI pool": a table of every SI cassette (index, spin, dimension, method label via the
/// cassette's own dimension, wavefunction storage) with its legend, then per cassette its
/// Cat|config|FON set|definition table, FON set = fon_channel_name of each generation and
/// pairing scheme whose geminals the configuration reads ("-" for none); a config listed by
/// an earlier cassette names that cassette instead of repeating its definition. Cassettes
/// are listed in `print_order` (canonical indices); `sector_2S` (indexed by run sector)
/// gives each cassette's spin. No-op without SI cassettes.
void print_si_pool(const std::vector<studio::Cassette>& si_cassettes,
                   const std::vector<int>& print_order, const studio::Cassette& sa_cassette,
                   const std::vector<int>& sector_2S);

}  // namespace report
}  // namespace reks
}  // namespace psi

#endif  // REKS_REPORT_H
