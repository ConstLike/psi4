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

#ifndef REKS_PROPERTIES_H
#define REKS_PROPERTIES_H

#include "reks_analysis.h"
#include "reks_cassette.h"
#include "reks_naturals.h"
#include "reks_population.h"
#include "reks_rdm.h"
#include "reks_report.h"
#include "reks_si_types.h"
#include "reks_stage.h"

#include "psi4/libmints/typedefs.h"

#include <array>
#include <functional>
#include <initializer_list>
#include <memory>
#include <string>
#include <vector>

namespace psi {

class Wavefunction;
class Molecule;
class BasisSet;

namespace reks {
namespace heff {
struct HeffResult;
}
namespace properties {

/// Analysis methods with a printed table.
enum PrintedAnalysis : int {
    kPrintedChirgwinCoulson = 0,
    kPrintedMayer,
    kPrintedWiberg,
    kPrintedRadical,
    kPrintedNto,
    kPrintedExciton,
    kPrintedFragmentCt,
    kPrintedFcd,
    kPrintedFed,
    kPrintedFsd,
    kPrintedEkt,
    kPrintedAnalysisCount
};

/// Inputs of the state-property functions; the references are valid for the calls only.
struct PropertyContext {
    const report::ReportFrame& frame;
    const std::vector<studio::Cassette>& si_cassettes;
    const std::vector<int>& si_spin2;                  ///< 2S of each SI cassette
    const analysis::Request& analysis;                 ///< SI_REKS_ANALYSIS
    std::shared_ptr<Molecule> molecule;
    std::shared_ptr<BasisSet> basisset;
    const std::vector<int>& ao2atom;                   ///< AO -> atom center
    const std::vector<std::vector<int>>& atom_to_ao;   ///< atom -> its AOs
    double change_min;                                 ///< SI_REKS_ANALYSIS_CHANGE_MIN
    StageBucket* stage;                                ///< post-SCF stage bucket, null = untimed
    std::function<void(const char*)> stage_log;        ///< post-SCF stage summary, null = off
    std::array<bool, kPrintedAnalysisCount>* printed;  ///< set for every printed analysis table
};

/// Result of state-property computation, all in atomic units. Transition
/// quantities are packed over pairs I < J (si_pair_index) and read the ordered
/// block <I|E_pq|J> with I the lower state: the electric moment is even under
/// I <-> J, the magnetic and velocity moments and the rotatory strengths odd.
struct SIProperties {
    /// Every member is sized over the property states n_rep = SIResult::n_prop:
    /// n_pairs = n_rep*(n_rep-1)/2, and si_pair_index takes n_rep as its bound. A
    /// member of a block SI_REKS_ANALYSIS does not compute is empty.
    std::vector<std::array<double, 3>> perm_dipole;   ///< [n_rep]
    std::vector<std::array<double, 3>> trans_dipole;  ///< [n_pairs] <I|mu|J>, mu = -r
    std::vector<std::array<double, 3>> vel_dipole;    ///< [n_pairs] <I|nabla|J>
    /// [n_pairs] m_IJ = 0.5 <I|-(r x nabla)|J>, the real vector Im<J|m|I> of the
    /// magnetic moment m = -L/2 (unit e hbar/m_e = 2 mu_B); origin of the frame.
    std::vector<std::array<double, 3>> mag_dipole;
    std::vector<double> osc_str;    ///< [n_pairs] f = 2/3 dE |mu|^2
    std::vector<double> osc_vel;    ///< [n_pairs] f = 2/(3 dE) |<nabla>|^2
    std::vector<double> rot_len;    ///< [n_pairs] R = mu . m
    std::vector<double> rot_vel;    ///< [n_pairs] R = -(<nabla> . m)/dE
    /// [n_rep] Cartesian quadrupole xx,xy,xz,yy,yz,zz (nuclear + electronic, origin 0).
    std::vector<std::array<double, 6>> quad;
    std::vector<std::array<double, 6>> tr_quad;  ///< [n_pairs] <I|Q|J>
    /// Atomic charges, row-major [state or pair][atom]: states Z_A - N_A, pairs
    /// -<I|N_A|J> with N_A the Mulliken or Lowdin population operator of atom A.
    std::vector<double> charges_M, charges_L;        ///< [n_rep * n_atom]
    std::vector<double> tr_charges_M, tr_charges_L;  ///< [n_pairs * n_atom]
    /// Atomic spin populations of 2S > 0 states at M_S = S, [n_rep * n_atom]:
    /// s_A(I) = sum_pq Q^I_pq g^A_pq, sum_A s_A = 2S; tr_spins_L the Lowdin transition
    /// spin populations <I|s_A|J> [n_pairs * n_atom] (FSD input). Empty for 2S = 0.
    std::vector<double> spins_M, spins_L;
    std::vector<double> tr_spins_L;
    /// Mayer and Wiberg-Lowdin bond indices of the state densities, [n_rep * n_atom^2].
    std::vector<double> mayer, wiberg;
    /// Moments of order l = 3..multipole_order, entry l - 3, Cartesian components in
    /// ao_multipoles order (n_comp = (l+1)(l+2)/2, nuclear + electronic, origin 0):
    /// states [n_rep * n_comp], transitions <I|M|J> [n_pairs * n_comp].
    std::vector<std::vector<double>> mpole, tr_mpole;
};

/// Cassette-independent one-electron property integrals over the frozen orbitals
/// (Ca_fock_transform): nuclear + core dipole and the active blocks of the dipole
/// (electron charge included), of -(r x nabla) as libmints stores it, and of
/// nabla; the two derivative operators are antisymmetric, so only their active
/// blocks carry cross-state content. Origin (0,0,0) of the frame throughout.
/// The quadrupole Q_ab = -r_a r_b follows the same pattern (components xx,xy,xz,
/// yy,yz,zz); the atomic population operators g^A_pq (reks::pop::atom_operators)
/// carry the core populations separately. Each group is built only when a computed
/// SI_REKS_ANALYSIS block reads it (reks::analysis::Request::needs_*); the others
/// stay empty.
struct PropertyIntegralCache {
    std::array<double, 3> mu_nuc  = {0.0, 0.0, 0.0};
    std::array<double, 3> mu_core = {0.0, 0.0, 0.0};
    std::array<std::vector<double>, 3> d_act;   ///< [axis][p*N_act+q] dipole
    std::array<std::vector<double>, 3> l_act;   ///< [axis][p*N_act+q] -(r x nabla)
    std::array<std::vector<double>, 3> n_act;   ///< [axis][p*N_act+q] nabla
    std::array<double, 6> q_nuc  = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    std::array<double, 6> q_core = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    std::array<std::vector<double>, 6> q_act;   ///< [comp][p*N_act+q] quadrupole
    std::vector<double> gM, gL;         ///< [A*N_act^2 + p*N_act+q] Mulliken / Lowdin
    std::vector<double> qM_core, qL_core;  ///< [A] core populations
    std::vector<double> Z;              ///< [A] nuclear charges
    std::vector<SharedMatrix> ao_dipole;      ///< AO dipole integrals (3)
    std::vector<SharedMatrix> ao_quadrupole;  ///< AO quadrupole integrals (6)
    /// Components of the orders l = 3..multipole_order in ao_multipoles order:
    /// active blocks [comp][p*N_act+q], nuclear and core parts [comp].
    int multipole_order = 0;
    std::vector<std::vector<double>> mp_act;
    std::vector<double> mp_nuc, mp_core;
};

/// Natural transition orbitals of every pair I < J of the reported states, rows
/// t = si_pair_index(I, J, n_rep): SVD of the ordered transition 1-RDM
/// T = rho^(IJ) = U diag(s) V^T, holes = U (bra index p), particles = V (ket index q),
/// columns by descending s.
struct StateNTO {
    int n_rep = 0;
    int n_trans = 0;                ///< n_rep (n_rep - 1) / 2
    int n_active = 0;
    std::vector<double> weights;    ///< [n_trans * n_active] w_k = s_k^2 / sum s^2
    std::vector<double> norm2;      ///< [n_trans] sum s^2 = |T|_F^2
    std::vector<double> pr;         ///< [n_trans] (sum s^2)^2 / sum s^4
    std::vector<double> holes;      ///< [n_trans * n_active^2] U, row p, column k
    std::vector<double> particles;  ///< [n_trans * n_active^2] V, row q, column k
};

/// Legend clause of the "*" gauge flag on f_len and f_vel.
inline constexpr const char* kGaugeFlagLegend =
    "* = length and velocity forms differ by more than a factor of 3 (tested when f_len or f_vel > 1e-3):\n"
    "the hypervirial relation |p| = dE |mu| does not hold for these approximate states; f is qualitative only.";

/// Length- and velocity-form oscillator strengths of one pair disagree: either exceeds 1e-3 and
/// f_vel / f_len lies outside [1/3, 3].
bool gauge_mismatch(double f_len, double f_vel);

/// nrow x ncol matrix from the row-major array v[r * ncol + c].
SharedMatrix flat_matrix(const std::string& name, const double* v, int nrow, int ncol);

/// Atom labels "<symbol><1-based index>", e.g. C1, H3.
std::vector<std::string> atom_labels(const Molecule& mol);

/// Theta = Q - tr(Q)/3 * 1 of a quadrupole packed xx,xy,xz,yy,yz,zz.
std::array<double, 6> traceless(const std::array<double, 6>& q);

/// Dipole table: one row per label, sym_x, sym_y, sym_z, |sym| [e a0] and |sym| [D]
/// (sym = "mu" or "dmu"); label column of width w.
void append_dipole_table(std::string& buf, int w, const char* sym, const std::vector<std::string>& labels,
                         const std::vector<std::array<double, 3>>& mu);

/// Quadrupole table: per label the rows Q_ij and Q_tl_ij = traceless(Q), columns
/// xx, xy, xz, yy, yz, zz; label column of width w.
void append_quadrupole_table(std::string& buf, int w, const std::vector<std::string>& labels,
                             const std::vector<std::array<double, 6>>& q);

/// Fragment (0-based) of every atom of mol, in the atoms_ order Molecule builds: the
/// fragments' full-atom ranges in turn, dummy atoms ("X") skipped. Empty for a
/// molecule of one fragment. Empty, with the reason in `skipped`, when a fragment is
/// ghost or absent or an atom is a ghost (Z = 0): such atoms leave the real atom list
/// or carry basis functions without electrons, so the fragment descriptors are not
/// defined.
std::vector<int> atom_fragments(const Molecule& mol, std::string& skipped);

/// Nuclear charges Z_A (ECP-reduced, as OEProp).
std::vector<double> nuclear_charges(const Molecule& mol);

/// Width of the "Pair" column of the pair tables over the first n_print states of SI
/// cassette K (labels of report::pair_label with the cassette argument).
int pair_label_width(int spin2, int n_print, int K);

/// Index K of `cassette` in si_cassettes; `cassette` must be an element of it.
int si_cassette_index(const std::vector<studio::Cassette>& si_cassettes,
                      const studio::Cassette& cassette);

/// Subsection title inside the block of `cassette`: `title`, then " [tag]" for a nonempty
/// `tag`, then ", cassette K" when the run has more than one SI cassette.
std::string cassette_title(const std::vector<studio::Cassette>& si_cassettes,
                           const studio::Cassette& cassette, const std::string& title,
                           const std::string& tag = "");

/// Tag of a property block: the SI_REKS_ANALYSIS names of `tasks` that `request` asks for,
/// comma-separated; every name of `tasks` when it asks for none of them.
std::string analysis_tag(const analysis::Request& request,
                         std::initializer_list<analysis::Task> tasks);

/// `==> State interaction: cassette K, METHOD <==` banner of an SI block; the label
/// reflects the cassette's own pool dimension. A later cassette of a spin adds one line
/// comparing its configuration count with the first cassette of that spin.
void print_si_block_header(const PropertyContext& ctx, const studio::Cassette& cassette, int K);

/// Build the cassette-independent property integrals the blocks of ctx.analysis
/// read; bv supplies the metric views of the same orbitals for the population
/// operators.
PropertyIntegralCache build_property_integral_cache(const PropertyContext& ctx,
                                                    const pop::BondViews& bv);

/// Pure: the task groups of ctx.analysis over the adiabatic 1-RDM rho_adiab (block-row
/// stride sir.n_prop) -- permanent multipoles; electric transition moments with f_len;
/// velocity / magnetic moments with f_vel and rotatory strengths; atomic charges of
/// states and pairs; bond indices of the states. A group not computed stays empty.
/// q_adiab: the adiabatic spin density at M_S = S in rho_adiab's layout, empty for 2S = 0;
/// non-empty, it adds the atomic spin populations and the open-shell bond-index term.
SIProperties compute_state_properties(const PropertyContext& ctx, const SIResult& sir,
                                      const std::vector<double>& rho_adiab,
                                      const std::vector<double>& q_adiab,
                                      const PropertyIntegralCache& ints,
                                      const pop::BondViews& bv);

/// Pure; empty when rho_adiab is empty or n_prop < 2.
StateNTO compute_state_nto(const PropertyContext& ctx, const SIResult& sir,
                           const std::vector<double>& rho_adiab);

/// Exciton and charge-transfer descriptors and natural difference orbitals of every
/// pair I < J of the reported states (reks::pop::exciton_descriptors), from the
/// ordered blocks rho^(IJ) and the difference densities rho^(JJ) - rho^(II), entries
/// ordered by si_pair_index(I, J, n_rep); atom_fragment maps atoms to the molecule's
/// fragments (empty for one fragment). Empty when rho_adiab is empty or n_prop < 2.
std::vector<pop::ExcitonDescriptors> compute_state_exciton(const PropertyContext& ctx,
                                                           const SIResult& sir,
                                                           const std::vector<double>& rho_adiab,
                                                           const PropertyIntegralCache& ints,
                                                           const std::vector<int>& atom_fragment);

/// Pure; returns empty when SI data is missing or the catalog carries no diabatic RDM.
StateNaturalOrbitals compute_state_natural(const PropertyContext& ctx,
                                           const studio::Cassette& cassette, const SIResult& sir,
                                           const std::vector<double>& rho_adiab);

/// Transitions (dE, electric moment, f_len; TRANSITION_DIPOLE) and velocity / magnetic
/// moments (f_vel, R_vel; E_TDM_VEL or M_TDM) of the pairs among the first n_print
/// states.
void print_state_transitions(const PropertyContext& ctx, const SIProperties& props,
                             const studio::Cassette& cassette, const SIResult& sir, int n_print);

/// Transition quadrupoles, atomic and transition charges and bond indices of the first
/// n_print states and the pairs among them, each table when ctx.analysis requests it;
/// props is packed over n_rep states.
void print_state_populations(const PropertyContext& ctx, const SIProperties& props,
                             const studio::Cassette& cassette, int n_rep, int n_print);

/// NTO weights, participation ratio and Omega (exc) of the pairs among the first
/// n_print states.
void print_state_nto(const PropertyContext& ctx, const StateNTO& nto,
                     const std::vector<pop::ExcitonDescriptors>& exc,
                     const studio::Cassette& cassette, int n_print);

/// Natural occupations and orbitals of the first n_print states; the integrity block of the
/// state 1-RDMs at level 4.
void print_state_natural(const PropertyContext& ctx, const StateNaturalOrbitals& nos, int K,
                         const studio::Cassette& cassette, int n_print);

/// Radical indices of the first n_print states; atomic unpaired populations are
/// exported only.
void print_state_radical(const PropertyContext& ctx, const naturals::RadicalIndices& rad,
                         const studio::Cassette& cassette, int n_print);

/// Exciton descriptors, hole/particle populations per atom and, for a fragmented
/// molecule (atom_fragment), the fragment CT and population tables over the pairs among
/// the first n_print states; exc holds the pairs I < J of n_rep reported states.
/// fragment_skip, when set, says why the fragment tables are absent.
void print_state_exciton(const PropertyContext& ctx,
                         const std::vector<pop::ExcitonDescriptors>& exc, int n_rep,
                         const studio::Cassette& cassette, int n_print,
                         const std::vector<int>& atom_fragment, const std::string& fragment_skip);

/// FCD (Lowdin, Mulliken) couplings of the pairs among the first n_print states and FED
/// couplings of the pairs of excited ones, per fragment pair F < G, in Eh and meV.
void print_fragment_couplings(const PropertyContext& ctx,
                              const std::vector<pop::FragmentCouplings>& cpl,
                              const studio::Cassette& cassette, int n_print);

/// SA-REKS FONs of run sector s (2S = spin2) at the snapshot fons, per generation the sector holds:
/// "SA-REKS [g ]FON", "SA-REKS [g ]FON GEMINALS", "SA-REKS [g ]FON ROOT SIGNS", each qualified
/// " (IN SPIN SECTOR 2S)" and, for s = 0, also unqualified. One column per active SA FON cell, ascending slot
/// then family root; rows as report::fill_fon_columns.
void register_sa_fon_wfn_variables(Wavefunction& wfn, const studio::Cassette& sa_cassette,
                                   const studio::FONSnapshot& fons, int s, int spin2);

/// SI-relaxed FONs of run sector s (2S = spin2): "SSR [g ]FON", "SSR [g ]FON GEMINALS",
/// "SSR [g ]FON ROOT SIGNS" as register_sa_fon_wfn_variables, over every FON cell of each generation the
/// sector populates (every slot's primary cell and the cells of the later families reading it).
void register_si_fon_wfn_variables(Wavefunction& wfn, const studio::Cassette& sa_cassette,
                                   const studio::FONSnapshot& fons, int s, int spin2);

/// Register SI-module data of cassette K as wfn variables: "SSR TOTAL ENERGIES (IN CASSETTE K)" (every physical
/// root), "SSR ROOT n (IN CASSETTE K) TOTAL ENERGY" and "SSR ROOT 0 (IN CASSETTE K) -> ROOT n (IN CASSETTE K)
/// EXCITATION ENERGY" (stored roots), with the unqualified names when primary_alias; "SSR CONFIGURATION
/// COEFFICIENTS / HAMILTONIAN / DRESSING / OVERLAP SPARSE (IN CASSETTE K)" qualified only, from REKS_REPORT_LEVEL 3
/// up. Q = " (IN CASSETTE K)"; "[Q]" = the Q name and, when primary_alias, the unqualified one. Property
/// arrays of the blocks ctx.analysis requests, n stored roots: per root "SSR ROOT n[Q] DIPOLE" (1 x 3),
/// "... MULLIKEN / LOWDIN CHARGES", "... MULLIKEN / LOWDIN SPINS" (1 x n_atom), "... MAYER / WIBERG LOWDIN
/// INDICES" (n_atom x n_atom); per pair 0 -> n "SSR ROOT 0[Q] -> ROOT n[Q] ELECTRIC TRANSITION DIPOLE MOMENT
/// (LEN) / (VEL)", "... MAGNETIC TRANSITION DIPOLE MOMENT" (1 x 3), "... TRANSITION MULLIKEN / LOWDIN CHARGES"
/// (1 x n_atom) with the collections of the same plural words (pairs I < J packed), and the scalars "...
/// OSCILLATOR STRENGTH (LEN) / (VEL)", "... ROTATORY STRENGTH (LEN) / (VEL)" with n x n collections "SSR
/// OSCILLATOR STRENGTHS (LEN)[Q]" (symmetric) and "SSR ROTATORY STRENGTHS (LEN)[Q]" (M_JI = -M_IJ, odd under
/// I <-> J); packed multipoles "SSR [TRACELESS ]QUADRUPOLES[Q]", "SSR [TRANSITION ](QUADRUPOLES | OCTUPOLES |
/// HEXADECAPOLES | 2^l-POLES)[Q]"; "SSR CONFIGURATION 1-RDMS SPARSE (IN CASSETTE K)" from level 3. heff:
/// Spectral H_eff result of the cassette (its SSR CONFIGURATION HAMILTONIAN / DRESSING carry D_W), null for a
/// Scalar cassette.
void register_si_wfn_variables(Wavefunction& wfn, const PropertyContext& ctx, int K,
                               const SIResult& sir, const heff::HeffResult* heff, const SIProperties& props,
                               bool primary_alias, const rdm::DiabaticRdm& rho_diab);

/// Register "SSR NTO WEIGHTS[Q]" (rows = pairs) and, qualified only, the AO holes / particles C_act U,
/// C_act V of every pair as "SSR ROOT I (IN CASSETTE K) -> ROOT J (IN CASSETTE K) NTO HOLES / PARTICLES",
/// for the pairs among the leading n_store states.
void register_nto_wfn_variables(Wavefunction& wfn, int K, const StateNTO& nto, int n_store,
                                const SharedMatrix& C_act, bool primary_alias);

/// Register per root n of the leading min(n_store, nos.n_states): "SSR ROOT n[Q] NATURAL OCCUPATIONS"
/// (1 x N) and, qualified only, "SSR ROOT n (IN CASSETTE K) ACTIVE NATURAL ORBITALS" (N x N) and "...
/// NATURAL ORBITALS" (AO, nso x N); C_act = the active AO columns the AO natural orbitals are expanded over.
void register_natural_wfn_variables(Wavefunction& wfn, int K, const StateNaturalOrbitals& nos, int n_store,
                                    const SharedMatrix& C_act, bool primary_alias);

/// DENSITIES: "SSR ACTIVE 1-RDMS (IN CASSETTE K)" (qualified only; rows I*n+J, cols p*N_act+q, n =
/// min(n_store, n_prop)) gathered from rho_adiab (stride n_prop); for a 2S > 0 cassette also "SSR ROOT
/// k[Q] ACTIVE SPIN 1-RDM" (N_act x N_act), the spin density at M_S = S from q_adiab (empty for 2S = 0).
void register_density_wfn_variables(Wavefunction& wfn, int K, const std::vector<double>& rho_adiab,
                                    const std::vector<double>& q_adiab, int n_prop,
                                    int n_store, int N_act, bool primary_alias);

/// Register "SSR ROOT n[Q] RADICAL INDICES" (1 x [y0, y1, N_D, N_U, N_U,nl]) and "SSR ROOT n[Q] UNPAIRED
/// ATOMIC POPULATIONS" (1 x n_atom) for the leading min(n_store, rad.n_states) states.
void register_radical_wfn_variables(Wavefunction& wfn, int K, const naturals::RadicalIndices& rad, int n_store,
                                    bool primary_alias);

/// Register, rows = pairs (si_pair_index): "SSR EXCITON DESCRIPTORS[Q]", "SSR DIFFERENCE DENSITY
/// EIGENVALUES[Q]" and, for a fragmented molecule, "SSR CT FRAGMENT DESCRIPTORS[Q]"; qualified only: "SSR CT
/// OMEGA ATOMS (IN CASSETTE K)" (n_pairs x n_atom^2), "SSR EXCITON HOLE / PARTICLE POPULATIONS (IN CASSETTE K)"
/// (n_pairs x n_atom), "SSR CT FRAGMENT HOLE / PARTICLE POPULATIONS (IN CASSETTE K)" (n_pairs x n_frag) and the
/// AO natural difference orbitals C_act V as "SSR ROOT I (IN CASSETTE K) -> ROOT J (IN CASSETTE K) NDO"
/// (nso x n_active); exc holds the pairs I < J of n_rep states, the pairs of the leading n_store are registered.
void register_exciton_wfn_variables(Wavefunction& wfn, int K,
                                    const std::vector<pop::ExcitonDescriptors>& exc, int n_rep,
                                    int n_store, const SharedMatrix& C_act, bool primary_alias);

/// Register, F and G 1-based: "SSR FCD LOWDIN COUPLINGS (FRAGMENTS F G)[Q]", "SSR FCD MULLIKEN COUPLINGS
/// (FRAGMENTS F G)[Q]", "SSR FSD COUPLINGS (FRAGMENTS F G)[Q]" (m x m) and "SSR FED COUPLINGS (FRAGMENTS F
/// G)[Q]" ((m-1) x (m-1), excited states 1..m-1), m = min(n_store, n_rep): the leading blocks of the
/// couplings computed over the n_rep states.
void register_coupling_wfn_variables(Wavefunction& wfn, int K, const std::vector<pop::FragmentCouplings>& cpl,
                                     int n_store, bool primary_alias);

}  // namespace properties
}  // namespace reks
}  // namespace psi

#endif  // REKS_PROPERTIES_H
