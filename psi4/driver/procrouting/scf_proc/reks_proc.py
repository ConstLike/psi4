#
# @BEGIN LICENSE
#
# Psi4: an open-source quantum chemistry software package
#
# Copyright (c) 2007-2026 The Psi4 Developers.
#
# The copyrights for code used from other parties are included in
# the corresponding files.
#
# This file is part of Psi4.
#
# Psi4 is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, version 3.
#
# Psi4 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License along
# with Psi4; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#
# @END LICENSE
#
"""
REKS reference: SCF option setup, GUESS READ orbital/FON transport, orbital restart staging
"""

import os
import re
import shutil
from typing import List, Tuple

import numpy as np
from qcelemental.molutil import kabsch_align

from psi4 import core

from ...p4util.exceptions import ValidationError
from .subclass_methods import _RHF_diis

# REKS inherits from HF (not RHF); its orbital gradient is REKS::compute_orbital_gradient (C++).
core.REKS.diis = _RHF_diis


def _reports(level):
    """True when REKS_REPORT_LEVEL >= level."""
    return core.get_option("SCF", "REKS_REPORT_LEVEL") >= level


def _report(text, level=2):
    """Print text when REKS_REPORT_LEVEL >= level (2: the run report)."""
    if _reports(level):
        core.print_out(text)


_MO_TOKEN_RE = re.compile(r'^(HOMO|LUMO)([+-]\d+)?$')


def _parse_mo_token(token: str, n_alpha: int) -> int:
    """Resolve a single GUESS_ACTIVE_WINDOW MO token to a 0-based MO index."""
    tok = token.strip().upper()
    if tok.lstrip('-').isdigit():
        return int(tok)
    m = _MO_TOKEN_RE.match(tok)
    if not m:
        raise ValidationError(f"GUESS_ACTIVE_WINDOW bad token: {token!r}")
    base = (n_alpha - 1) if m.group(1) == 'HOMO' else n_alpha
    return base + (int(m.group(2)) if m.group(2) else 0)


def _window_to_swaps(window: List, dest: List[int], n_alpha: int, nmo: int) -> List[Tuple[int, int]]:
    """Resolve a GUESS_ACTIVE_WINDOW spec into the swap pairs that move the listed
    MOs into columns `dest`, in the listed order."""
    if len(window) != len(dest):
        raise ValidationError(
            f"GUESS_ACTIVE_WINDOW lists {len(window)} orbitals but the active space holds "
            f"{len(dest)}: {list(window)}")
    src = [_parse_mo_token(str(tok), n_alpha) for tok in window]
    for tok, i in zip(window, src):
        if not (0 <= i < nmo):
            raise ValidationError(
                f"GUESS_ACTIVE_WINDOW entry {tok!r} resolves to MO {i}, outside the {nmo} "
                "orbitals of the guess wavefunction")
    repeated = sorted({i for i in src if src.count(i) > 1})
    if repeated:
        raise ValidationError(
            f"GUESS_ACTIVE_WINDOW names MO {repeated} more than once: {list(window)}")
    if dest and dest[-1] >= nmo:
        raise ValidationError(
            f"GUESS_ACTIVE_WINDOW: active columns reach {dest[-1]}, past the {nmo} orbitals "
            "of the guess wavefunction")

    cur = list(range(nmo))  # cur[k] = guess MO currently in column k
    swaps: List[Tuple[int, int]] = []
    for p, i in zip(dest, src):
        k = cur.index(i)
        if k == p:
            continue
        swaps.append((p, k))
        cur[p], cur[k] = cur[k], cur[p]
    return swaps


def _apply_mo_swaps(C: core.Matrix, swaps: List[Tuple[int, int]]) -> None:
    """Swap MO columns of the single irrep in-place."""
    nso = C.rowdim()[0]
    for i, j in swaps:
        for mu in range(nso):
            tmp = C.get(0, mu, i)
            C.set(0, mu, i, C.get(0, mu, j))
            C.set(0, mu, j, tmp)


def _sym_lowdin(block, S):
    """Symmetric Lowdin orthonormalization in metric S: C -> C (C^T S C)^{-1/2}."""
    T = block.T @ S @ block
    w, V = np.linalg.eigh(T)
    w = np.maximum(w, 1e-10)
    return block @ ((V * (1.0 / np.sqrt(w))) @ V.T)


def _project_out(C_low, block, S):
    """X = block - C_low (C_low^T S block), applied twice, then in-block Lowdin in metric S (C_low orthonormal in S).

    The second pass keeps C_low^T S X = 0 to machine precision before the Lowdin rescales a near-dependent X.
    """
    L = C_low.T @ S
    X = block - C_low @ (L @ block)
    X -= C_low @ (L @ X)
    return _sym_lowdin(X, S)


def _reks_block_basis_projection(Ca_in, old_wfn, scf_wfn):
    """Block-wise Werner-Knowles projection preserving REKS orbital pair structure.

    Keeps the [core | active | virtual] partition and the per-pair structure
    inside active intact:

      1. Per-block Werner projection: each of {core, active, virtual} projects on
         its own, so the Lowdin within a block cannot mix orbitals across blocks.
      2. Hierarchical Gram-Schmidt + within-block Lowdin in Werner-Knowles 1985
         Sec. II.B order (active against core, then virtual against [core,
         active]) -- restores cross-block orthogonality exactly.
      3. Per-pair Procrustes inside active: builds a per-pair Werner reference and
         rotates the current active onto it via the closest unitary, recovering the
         GVB pair character that orthonormalizing the active block as a whole mixes.

    GVB pair layout (G=2): pair_k = (active_MO_k, active_MO_{M-1-k})
      REKS(2,2): pair 0 = (0, 1)
      REKS(4,4): pair 0 = (0, 3), pair 1 = (1, 2)
      REKS(6,6): pair 0 = (0, 5), pair 1 = (1, 4), pair 2 = (2, 3)

    Works for any REKS(N,M) active space with G=2 in C1 symmetry.
    """
    reks_spec = core.get_option("SCF", "REKS")
    N_act_e   = int(round(reks_spec[0]))
    n_act     = int(round(reks_spec[1]))
    G         = 2  # GVB(2): orbitals per geminal pair (structural invariant)
    nelectron = old_wfn.nalpha() + old_wfn.nbeta()
    Ncore     = (nelectron - N_act_e) // 2
    nmo       = old_wfn.nmopi()[0]
    n_virt    = nmo - Ncore - n_act
    n_pairs   = (n_act + 1) // G

    old_basis = old_wfn.basisset()
    new_basis = scf_wfn.basisset()
    nso_new   = new_basis.nbf()

    Ca_np = np.asarray(Ca_in)
    active_cols = list(range(Ncore, Ncore + n_act))

    def werner(cols):
        """Columns cols of Ca_in Werner-projected onto the new basis (nso_new x len(cols))."""
        block_mat = core.Matrix.from_array(Ca_np[:, cols].copy())
        return np.asarray(scf_wfn.basis_projection(block_mat, core.Dimension([len(cols)]), old_basis, new_basis))

    _report(f"  REKS block projection: Ncore={Ncore} n_active={n_act} n_pairs={n_pairs} n_virtual={n_virt}\n", 4)

    # Per-block Werner projection (core / active / virtual) through
    # Wavefunction.basis_projection (Polly, R. et al. Mol. Phys. 2004, 102, 2311).
    # Each block projects on its own, so the Lowdin T^{-1/2} inside it cannot mix
    # orbitals across blocks: only in-block orthonormality holds after this loop.
    blocks = []
    if Ncore > 0:
        blocks.append(list(range(0, Ncore)))
    blocks.append(active_cols)
    if n_virt > 0:
        blocks.append(list(range(Ncore + n_act, nmo)))

    C_proj = np.zeros((nso_new, nmo))
    for cols in blocks:
        C_proj[:, cols] = werner(cols)

    # Hierarchical Gram-Schmidt + within-block Lowdin (Werner, H.-J.; Knowles, P. J.
    # J. Chem. Phys. 1985, 82, 5053, Sec. II.B): successive symmetric orthogonalization
    # within ordered subspaces, core > active > virtual. The order is mandatory --
    # correcting active against core first makes [core, active] jointly orthonormal,
    # which is what makes the virtual subtraction below exact.
    mints = core.MintsHelper(new_basis)
    S_new = np.asarray(mints.ao_overlap())

    # Active <- project out core, then in-block Lowdin; virtual <- project out (core + active), likewise.
    if Ncore > 0:
        C_proj[:, active_cols] = _project_out(C_proj[:, :Ncore], C_proj[:, active_cols], S_new)
    if n_virt > 0:
        C_proj[:, Ncore + n_act:] = _project_out(C_proj[:, :Ncore + n_act], C_proj[:, Ncore + n_act:], S_new)

    # Procrustes within the active block. Orthonormalizing the active block as a
    # whole (n_act x n_act) mixes orbitals across GVB pairs, so the reference is
    # built by Werner-projecting each pair's columns separately, the Lowdin within a
    # pair preserving pair character. R = U V^T from M = C_act^T S C_ref =
    # U Sigma V^T minimizes |C_act R - C_ref|_S; unitary within the active subspace,
    # it leaves orthogonality to core and virtual intact.
    C_ref_act = np.zeros((nso_new, n_act))
    for p in range(n_pairs):
        i_bond = Ncore + p
        i_anti = Ncore + (n_act - 1 - p)
        cols = [i_bond] if i_bond == i_anti else [i_bond, i_anti]
        pblock = werner(cols)
        for k, c in enumerate(cols):
            C_ref_act[:, c - Ncore] = pblock[:, k]

    C_g_act = C_proj[:, active_cols]
    M = C_g_act.T @ S_new @ C_ref_act
    U_svd, sigma, Vt_svd = np.linalg.svd(M)
    R_procrustes = U_svd @ Vt_svd
    C_proj[:, active_cols] = C_g_act @ R_procrustes

    if _reports(4):
        max_offdiag = np.max(np.abs(R_procrustes - np.diag(np.diag(R_procrustes))))
        core.print_out(
            f"  REKS Procrustes: max|R_offdiag| = {max_offdiag:.6e} "
            f"sigma = [{' '.join(f'{s:.8f}' for s in sigma)}]\n")

    return core.Matrix.from_array(C_proj)


def _shell_rotations(basis, Q):
    """Rotation matrices D of the basis shells under the proper rotation Q, {am: D}.

        chi_m(Q^T r) = sum_n chi_n(r) D_nm   (r from the shell centre)

    D depends on the angular momentum and on the spherical / Cartesian form only. For each
    am it is solved from the values of one shell, the one with the smallest exponent, at
    points around its centre; a point and its rotated image have the same radial factor.
    """
    shells = {}
    for s in range(basis.nshell()):
        shell = basis.shell(s)
        alpha = min(shell.exp(p) for p in range(shell.nprimitive))
        if shell.am not in shells or alpha < shells[shell.am][0]:
            shells[shell.am] = (alpha, s)

    atoms = np.array(basis.molecule().geometry())
    rotations = {}
    for am, (_, s) in shells.items():
        shell = basis.shell(s)
        first = basis.shell_to_basis_function(s)
        cols = slice(first, first + shell.nfunction)
        center = atoms[basis.shell_to_center(s)]
        points = np.random.default_rng(0).normal(size=(4 * shell.ncartesian, 3))
        values, rotated = (np.array([basis.compute_phi(*(center + r))[cols] for r in x])
                           for x in (points, points @ Q))
        rotations[am] = np.linalg.lstsq(values, rotated, rcond=None)[0]
    return rotations


def _follow_frame(old_wfn, molecule):
    """Carry the saved run old_wfn, in place, along the rigid motion of its atoms to `molecule`.

        R_new ~ Q R_old + t,   chi_m(Q^T r) = sum_n chi_n(r) D_nm,   C -> D C

    Q, t: least-squares fit over proper rotations (Kabsch). The motion is applied when it
    accounts for more than half of the squared displacement of the atoms; otherwise (an
    internal distortion, another atom sequence) old_wfn stays as saved.
    """
    old_mol = old_wfn.molecule()
    symbols, old_symbols = ([mol.symbol(a) for a in range(mol.natom())] for mol in (molecule, old_mol))
    if symbols != old_symbols:
        return
    old = np.array(old_mol.geometry())
    new = np.array(molecule.geometry())
    _, U, shift = kabsch_align(new, old)
    moved = (old - shift) @ U
    if np.sum((new - moved)**2) >= 0.5 * np.sum((new - old)**2):
        return

    basis = old_wfn.basisset()
    D = _shell_rotations(basis, U.T)
    for C in (old_wfn.Ca(), old_wfn.Cb()):
        for s in range(basis.nshell()):
            first = basis.shell_to_basis_function(s)
            rows = slice(first, first + basis.shell(s).nfunction)
            C.np[rows] = D[basis.shell(s).am] @ C.np[rows]

    for a, step in enumerate(moved - old):
        basis.move_atom(a, core.Vector3(*step))
    old_mol.fix_com(True)
    old_mol.fix_orientation(True)
    old_mol.set_geometry(core.Matrix.from_array(moved))
    old_mol.update_geometry()
    _report("  GUESS READ: saved orbitals carried along the rigid motion of the molecule\n")


def _geometry_follow_projection(Ca_in, target_wfn, n_low=None):
    """Diabatic transport: fixed MO coefficients, block Lowdin vs new S.

        C_low  -> C_low (C_low^T S_new C_low)^{-1/2}
        C_virt -> orthonormal complement of C_low in S_new

    Lowdin is confined to [0, n_low) so near-linearly-dependent diffuse
    virtuals (large AO coefficients) cannot mix into the low orbitals.

    Args:
      Ca_in:      MO coefficients (nso x nmo), current basis
      target_wfn: wavefunction supplying S() as AO metric
      n_low:      size of the occupied+active block; None applies Lowdin globally
    """
    S_new = np.asarray(target_wfn.S())
    C = np.asarray(Ca_in)
    nmo = C.shape[1]
    if n_low is None or n_low <= 0 or n_low >= nmo:
        n_low = nmo

    C_low = _sym_lowdin(C[:, :n_low], S_new)
    if n_low >= nmo:
        return core.Matrix.from_array(C_low)
    C_virt = _project_out(C_low, C[:, n_low:], S_new)
    return core.Matrix.from_array(np.hstack([C_low, C_virt]))


def force_scf_options(post_scf):
    """Set the SCF options a REKS reference requires; refuse REKS as a post-SCF reference."""
    if post_scf:
        raise ValidationError("REFERENCE REKS is a complete calculation and is not a reference for "
                              "post-SCF methods.")
    # REKS optimizes the ensemble of microstate densities with its own GVB-DIIS/TRAH; external orbital
    # optimizers are refused, and a non-INTERNAL package default is replaced by INTERNAL.
    if core.get_option("SCF", "ORBITAL_OPTIMIZER_PACKAGE") != "INTERNAL":
        if core.has_option_changed("SCF", "ORBITAL_OPTIMIZER_PACKAGE"):
            raise ValidationError("Not supported for REFERENCE REKS: ORBITAL_OPTIMIZER_PACKAGE "
                                  f"{core.get_option('SCF', 'ORBITAL_OPTIMIZER_PACKAGE')}; REKS optimizes "
                                  "its ensemble of microstate densities with its own GVB solver.")
        core.set_local_option("SCF", "ORBITAL_OPTIMIZER_PACKAGE", "INTERNAL")
    # The base SCF accelerators act on a single-determinant Fock and would corrupt the REKS
    # update (own GVB-DIIS / TRAH solver), so they are off.
    core.set_local_option("SCF", "DIIS", False)
    core.set_local_option("SCF", "SOSCF", False)
    core.set_local_option("SCF", "SCF_INITIAL_ACCELERATOR", "NONE")
    # Level shift held to convergence (cutoff 0: the base iterator would drop it at
    # Dnorm <= LEVEL_SHIFT_CUTOFF); user-set values win.
    if not core.has_option_changed("SCF", "LEVEL_SHIFT"):
        core.set_local_option("SCF", "LEVEL_SHIFT", 0.6)
    if not core.has_option_changed("SCF", "LEVEL_SHIFT_CUTOFF"):
        core.set_local_option("SCF", "LEVEL_SHIFT_CUTOFF", 0.0)


def validate_active_window(scf_wfn):
    """Check GUESS_ACTIVE_WINDOW against the reference and the guess of scf_wfn."""
    # The active window addresses REKS runs; anything else reports and ignores it.
    if core.get_option('SCF', 'GUESS_ACTIVE_WINDOW'):
        if not isinstance(scf_wfn, core.REKS):
            core.print_out("  GUESS_ACTIVE_WINDOW ignored: it fills a REKS active space and "
                           f"this run is {core.get_option('SCF', 'REFERENCE')}.\n")
        elif core.get_option('SCF', 'GUESS') != 'READ':
            raise ValidationError(
                "GUESS_ACTIVE_WINDOW reorders the orbitals taken from the READ guess and needs "
                f"GUESS READ; this REKS run guesses with {core.get_option('SCF', 'GUESS')}, "
                "which builds its orbitals inside the SCF and leaves nothing to reorder.")


def read_guess(scf_wfn, old_wfn, read_filename, scf_molecule):
    """Set the REKS guess orbitals and FONs of scf_wfn from old_wfn."""
    old_is_reks = (old_wfn.name() == "REKS")

    # Rows of the saved orbitals must match the source basis as rebuilt under this run's PUREAM.
    n_rows = old_wfn.Ca().rowdim().sum()
    if n_rows != old_wfn.basisset().nbf():
        raise ValidationError(
            f"GUESS READ: the saved orbitals have {n_rows} basis-function rows, but the "
            f"source basis rebuilt under this run's PUREAM has {old_wfn.basisset().nbf()}; the file "
            "was written with the other PUREAM setting. Use the PUREAM of the source calculation.")
    _follow_frame(old_wfn, scf_molecule)
    # Full MO set: active virtuals carry occupation.
    Ca_in =old_wfn.Ca_subset("SO", "ALL")
    Cb_in = old_wfn.Cb_subset("SO", "ALL")

    window = core.get_option('SCF', 'GUESS_ACTIVE_WINDOW')
    swaps = []
    if window:
        dest = scf_wfn.get_active_mo_indices()
        swaps = _window_to_swaps(window, dest, old_wfn.nalpha(), Ca_in.coldim()[0])
        _apply_mo_swaps(Ca_in, swaps)
        if Cb_in is not Ca_in:
            _apply_mo_swaps(Cb_in, swaps)
        _report(f"  GUESS READ: active window {list(window)} -> MO columns {dest} (swaps {swaps})\n")

    # Orbitals are copied only when basis name, size and geometry all match; otherwise they are
    # re-orthonormalized against the new S (basis projection).
    same_basis_name = (old_wfn.basisset().name() == scf_wfn.basisset().name()
                       and old_wfn.basisset().nbf() == scf_wfn.basisset().nbf())
    old_geom = np.asarray(old_wfn.molecule().geometry())
    new_geom = np.asarray(scf_molecule.geometry())
    same_geometry = (old_geom.shape == new_geom.shape
                     and np.allclose(old_geom, new_geom, atol=1e-12, rtol=0.0))

    # Dispatch on (same basis?, same geometry?, old wfn is REKS?): copy, transport, project, or both.
    if same_basis_name and same_geometry:
        _report(f"  Reading orbitals from file {read_filename}, no projection.\n\n")
        pCa, pCb = Ca_in, Cb_in

    elif old_is_reks and same_basis_name:
        _report(
            f"  Reading orbitals from file {read_filename}, following orbitals to the new\n"
            "  geometry (diabatic transport: fixed MO coefficients + block Lowdin).\n\n")
        core.timer_on("REKS: guess geometry follow")
        n_low = scf_wfn.get_Ncore() + scf_wfn.n_active_orbitals()
        pCa = _geometry_follow_projection(Ca_in, scf_wfn, n_low)
        core.timer_off("REKS: guess geometry follow")
        pCb = pCa

    elif old_is_reks and same_geometry:
        # Pair-preserving Werner projection.
        _report(f"  Reading orbitals from file {read_filename}, projecting to new basis.\n")
        _report("  Computing basis projection from %s to %s\n\n" % (
            old_wfn.basisset().name(), scf_wfn.basisset().name()))
        core.timer_on("REKS: guess basis projection")
        pCa = _reks_block_basis_projection(Ca_in, old_wfn, scf_wfn)
        core.timer_off("REKS: guess basis projection")
        pCb = pCa

    elif old_is_reks:
        # Project at old geometry, then transport.
        _report(
            f"  Reading orbitals from file {read_filename}, projecting to new basis then\n"
            "  following to new geometry.\n\n")
        core.timer_on("REKS: guess basis+geometry projection")
        old_geom_new_basis = core.Wavefunction.build(
            old_wfn.molecule(), core.get_global_option('BASIS'))
        pCa_old_geom = _reks_block_basis_projection(Ca_in, old_wfn, old_geom_new_basis)
        n_low = scf_wfn.get_Ncore() + scf_wfn.n_active_orbitals()
        pCa = _geometry_follow_projection(pCa_old_geom, scf_wfn, n_low)
        core.timer_off("REKS: guess basis+geometry projection")
        pCb = pCa

    else:
        if not same_basis_name:
            _report(f"  Reading orbitals from file {read_filename}, projecting to new basis.\n")
            _report("  Computing basis projection from %s to %s\n\n" % (
                old_wfn.basisset().name(), scf_wfn.basisset().name()))
        else:
            _report(f"  Reading orbitals from file {read_filename}, projecting to new geometry.\n")
            _report("  Same basis name but atoms moved; cross-geometry basis_projection\n"
                    "  (Polly et al., Mol. Phys. 102, 2311 (2004)).\n\n")
        # Full MO set.
        nmopi = old_wfn.nmopi()
        pCa = scf_wfn.basis_projection(Ca_in, nmopi, old_wfn.basisset(), scf_wfn.basisset())
        pCb = scf_wfn.basis_projection(Cb_in, nmopi, old_wfn.basisset(), scf_wfn.basisset())

    scf_wfn.guess_Ca(pCa)
    scf_wfn.guess_Cb(pCb)

    # REKS -> REKS hot restart: transport the FON of every generation and spin sector, matched by 2S
    # (2S <= M); guess_fon / guess_fon_upper return False for a 2S this run does not hold.
    if old_is_reks:
        new_n_e, new_n_o = (int(round(x)) for x in core.get_option("SCF", "REKS"))
        saved = [(gen, two_s, core.REKS.sa_fon_psivar_name(gen, two_s))
                 for two_s in range(new_n_o + 1) for gen in range(core.REKS.max_fon_generations())]
        saved = [(gen, two_s, name) for gen, two_s, name in saved if old_wfn.has_array_variable(name)]
        if saved:
            old_n_e = int(round(old_wfn.scalar_variable("REKS ACTIVE ELECTRONS")))
            old_n_o = int(round(old_wfn.scalar_variable("REKS ACTIVE ORBITALS")))
            if (old_n_e, old_n_o) == (new_n_e, new_n_o):
                for gen, two_s, name in saved:
                    fon = old_wfn.array_variable(name)
                    if gen == 0:
                        taken = scf_wfn.guess_fon(fon, two_s)
                    else:
                        taken = scf_wfn.guess_fon_upper(gen, fon, two_s)
                    if taken and _reports(4):
                        core.print_out(f"  REKS READ: transporting {name} {fon.to_array().flatten().tolist()} "
                                       "from saved wavefunction\n")
            else:
                _report(f"  REKS READ: active space mismatch "
                        f"({old_n_e},{old_n_o}) -> ({new_n_e},{new_n_o}); "
                        f"FON not restored, falling back to default\n")
        else:
            _report(
                "  REKS READ: saved wavefunction has no FON slot; "
                "falling back to default (cold-start convergence expected)\n")
        _transport_env_state(scf_wfn, old_wfn, pCa, swaps)


_ENV_STATE_ARRAYS = ("REKS ENV STATE ACTIVE DENSITY", "REKS ENV STATE VECTOR", "REKS ENV STATE META")


_ENV_STATE_SPAN_MIN = 0.9


def _transport_env_state(scf_wfn, old_wfn, Ca_guess, swaps):
    """Hand the SI-state polarizer of a saved REKS run to scf_wfn.guess_env_state.

    G_P is the active block of rho_P on the saved active orbitals C_old,act, c_P the SI vector of the polarizer
    over the configurations of its cassette. M = C_old,act^T S(old, new) C_guess,act. The guess active orbitals
    continue the saved ones when no GUESS_ACTIVE_WINDOW swap was applied and every column i has its largest
    |M_ij| at j = i with M_ii > 0: G_P and c_P are passed as they are. Otherwise the configurations no longer
    continue (c_P dropped) and G_P is projected onto the guess active orbitals, G = M^T G_P M (the active block
    of C_old,act G_P C_old,act^T); G is the first polarizer when the two active spans coincide (smallest
    singular value of M >= _ENV_STATE_SPAN_MIN), else only the reference of the density selection of P.
    """
    arrays = old_wfn.array_variables()
    if not all(name in arrays for name in _ENV_STATE_ARRAYS):
        return
    G = np.asarray(arrays[_ENV_STATE_ARRAYS[0]].np)
    vec = arrays[_ENV_STATE_ARRAYS[1]]
    meta = arrays[_ENV_STATE_ARRAYS[2]]
    act = list(scf_wfn.get_active_mo_indices())
    n_e = int(round(old_wfn.scalar_variable("REKS ACTIVE ELECTRONS")))
    old_ncore = (old_wfn.nalpha() + old_wfn.nbeta() - n_e) // 2
    old_act = list(range(old_ncore, old_ncore + int(round(old_wfn.scalar_variable("REKS ACTIVE ORBITALS")))))
    if len(old_act) != len(act) or G.shape != (len(act), len(act)):
        _report("  REKS READ: SI-state polarizer not transported (another active space)\n")
        return

    S12 = np.asarray(core.MintsHelper(old_wfn.basisset()).ao_overlap(old_wfn.basisset(), scf_wfn.basisset()).np)
    C_old = np.asarray(old_wfn.Ca_subset("SO", "ALL").np)[:, old_act]
    M = C_old.T @ S12 @ np.asarray(Ca_guess.np)[:, act]
    if not swaps and all(int(np.argmax(np.abs(M[i]))) == i and M[i, i] > 0.0 for i in range(len(act))):
        scf_wfn.guess_env_state(core.Matrix.from_array(G), vec, meta, True)
        _report("  REKS READ: SI-state polarizer transported (active density, SI vector)\n")
        return

    span = float(np.linalg.svd(M, compute_uv=False).min())
    first = span >= _ENV_STATE_SPAN_MIN
    scf_wfn.guess_env_state(core.Matrix.from_array(M.T @ G @ M), None, meta, first)
    reason = "GUESS_ACTIVE_WINDOW" if swaps else "the guess active orbitals do not continue the saved ones"
    _report(f"  REKS READ: SI-state polarizer transported as its density projected on the guess active "
            f"orbitals ({reason}; smallest active overlap singular value {span:.6f}: "
            f"{'first polarizer' if first else 'reference of the selection only'}); SI vector dropped\n")


def _mo_label(i: int, homo: int) -> str:
    """GUESS_ACTIVE_WINDOW label of MO i: HOMO-k, HOMO, LUMO or LUMO+k, HOMO = MO homo."""
    if i <= homo:
        return f"HOMO-{homo - i}" if i < homo else "HOMO"
    return f"LUMO+{i - homo - 1}" if i > homo + 1 else "LUMO"


def missing_restart_error(name, read_filename, scf_wfn):
    """Build the ValidationError for a REKS GUESS READ without a saved wavefunction."""
    # Active columns a, b, c, ... at MOs act[0..M-1]; units from the catalog (REKS.active_units).
    # Window: the MOs of columns a .. M-2, then the MO past the last column; HOMO = MO nalpha - 1.
    act = list(scf_wfn.get_active_mo_indices())
    homo = scf_wfn.nalpha() - 1
    columns = "abcdefghijklmnopqrstuvwxyz"[:len(act)]
    units = ", ".join("(" + ", ".join(columns[c] for c in u) + ")" for u in scf_wfn.active_units())
    units = f"; the GVB units are {units}" if units else ""
    window = [_mo_label(i, homo) for i in act[:-1]] + [_mo_label(act[-1] + 1, homo)]
    return ValidationError(
        f"REKS GUESS=READ: no saved orbitals to read.\n"
        f"  looked for: {read_filename}\n"
        "Pick one:\n"
        "\n"
        "# A. two calls in one run: 1st saves, 2nd reads\n"
        "    psi4.set_options({'guess': 'sad'})\n"
        f"    psi4.energy('{name}')\n"
        "    psi4.set_options({'guess': 'read'})\n"
        f"    psi4.energy('{name}')\n"
        "\n"
        "# B. save to a file, restart in a later run\n"
        "    psi4.set_options({'guess': 'sad'})\n"
        f"    e, wfn = psi4.energy('{name}', return_wfn=True)\n"
        "    wfn.to_file('orbitals.npy')\n"
        f"    psi4.energy('{name}', restart_file='orbitals.npy')\n"
        "\n"
        "# C. PSIthon input deck\n"
        "    set guess sad\n"
        f"    energy('{name}')\n"
        "    set guess read\n"
        f"    energy('{name}')\n"
        "\n"
        "# D. optimization from the file saved in B\n"
        f"    psi4.optimize('{name}', restart_file='orbitals.npy')\n"
        "\n"
        "# Tip. GUESS_ACTIVE_WINDOW lists the guess MOs that fill the active orbitals\n"
        f"  {', '.join(columns)} in column order{units}.\n"
        "  Fill each unit with the bonding and antibonding orbitals of one bond, a\n"
        "  one-orbital unit with the radical orbital (check the guess orbitals, e.g.\n"
        "  in a molden file):\n"
        f"    psi4.set_options({{'guess_active_window': {window}}})")


def stage_restart_npy(molecule, restart_file, caller, announce=True):
    """Stage a user orbital .npy into the checkpoint the first SCF reads, set GUESS=READ.

    Each item is copied to <prefix>.180.npy under the active WRITER_FILE_LABEL.
    Every item must name an existing .npy orbital file (`<item>` or `<item>.npy`);
    otherwise raises ValidationError (not a .npy / wrong type) or FileNotFoundError
    before any SCF.
    """
    restart_items = restart_file
    if not isinstance(restart_items, (list, tuple)):
        restart_items = (restart_items, )
    psi_scratch = core.IOManager.shared_object().get_default_path()
    prefix = os.path.split(os.path.abspath(core.get_writer_file_prefix(molecule.name())))[1]
    for item in restart_items:
        if not isinstance(item, (str, os.PathLike)):
            raise ValidationError(f"{caller}(restart_file={item!r}): restart_file takes the path of a .npy "
                                  "orbital file written by wfn.to_file(), e.g. restart_file='orbitals.npy'.")
        item = os.fspath(item)
        src = item if item.endswith(".npy") else item + ".npy"
        if not os.path.isfile(src):
            if os.path.isfile(item):
                raise ValidationError(
                    f"{caller}(restart_file='{item}'): not a .npy orbital file. {caller}() reads only the "
                    ".npy file written by wfn.to_file(); binary checkpoints are read by energy() alone.")
            raise FileNotFoundError(
                f"{caller}(restart_file='{item}'): orbital file not found.\n"
                f"  looked for: {os.path.abspath(src)}\n"
                f"  current directory: {os.getcwd()}\n"
                "The orbitals were asked to be read and there is nothing to read: the name is misspelt or the\n"
                "path does not lead to the file. A relative path is taken from the current directory at the\n"
                "moment of the call; a driver that changes directory (e.g. PyUNIxMD runs in its scratch\n"
                "directory) needs an absolute path:\n"
                "    seed = os.path.abspath('orbitals.npy')   # at the top of the script\n"
                f"    psi4.{caller}(..., restart_file=seed)\n"
                "The file is the one written by wfn.to_file('orbitals') (the .npy suffix is added).")
        shutil.copy(src, os.path.join(psi_scratch, prefix + ".180.npy"))
        core.set_local_option('SCF', 'GUESS', 'READ')
        if announce:
            core.print_out(f"  {caller}: seeding orbital guess from {src} (GUESS set to READ).\n")


def findif_point_keywords(keywords, label, displaced):
    """Keywords of one point of a finite difference whose points run in one process.

    All points share the checkpoint of WRITER_FILE_LABEL (`label` when unset). The
    reference point keeps the guess of the run and its GUESS_ACTIVE_WINDOW and writes
    its converged orbitals; a displaced point reads those, already in the window order.
    A reference point that reads its guess finds it only under the label of the run.
    GUESS is passed as the plain option: p4util.set_options skips SCF__GUESS READ.
    """
    point = dict(keywords)
    guess = point.pop("SCF__GUESS", point.get("GUESS"))
    if displaced:
        guess = "READ"
        for key in ("GUESS_ACTIVE_WINDOW", "SCF__GUESS_ACTIVE_WINDOW"):
            point.pop(key, None)
    if guess is not None:
        point["GUESS"] = guess
    if displaced or guess != "READ":
        point.setdefault("WRITER_FILE_LABEL", label)
    return point


def clear_guess_active_window():
    """Clear the SCF READ-guess active window, GUESS_ACTIVE_WINDOW.

    The window is a one-time permutation on GUESS READ; left set, it would permute
    already-ordered orbitals again at every later point.
    """
    if core.get_option('SCF', 'GUESS_ACTIVE_WINDOW'):
        core.print_out("  optimize: clearing SCF GUESS_ACTIVE_WINDOW "
                       "(orbitals are reused already-ordered each point).\n")
        core.set_local_option('SCF', 'GUESS_ACTIVE_WINDOW', [])
