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

from psi4 import core

from ...p4util.exceptions import ValidationError
from ...p4util.python_helpers import _reks_sector_psivar
from .subclass_methods import _RHF_diis

# REKS inherits from HF (not RHF); its orbital gradient is REKS::compute_orbital_gradient (C++).
core.REKS.diis = _RHF_diis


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
    """Swap MO columns in-place. nirrep=1 only."""
    if C.nirrep() != 1:
        raise ValidationError("MO column swap: nirrep>1 not supported")
    nmo = C.coldim()[0]
    nso = C.rowdim()[0]
    for i, j in swaps:
        if not (0 <= i < nmo and 0 <= j < nmo):
            raise ValidationError(
                f"MO column swap index out of range: ({i},{j}), nmo={nmo}")
        if i == j:
            continue
        for mu in range(nso):
            tmp = C.get(0, mu, i)
            C.set(0, mu, i, C.get(0, mu, j))
            C.set(0, mu, j, tmp)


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

    if core.get_option("SCF", "REKS_REPORT_LEVEL") >= 4:
        core.print_out(
            f"  REKS block projection: Ncore={Ncore} n_active={n_act} n_pairs={n_pairs} "
            f"n_virtual={n_virt}\n")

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
        ncol = len(cols)
        block_mat = core.Matrix.from_array(Ca_np[:, cols].copy())
        dim_col = core.Dimension([ncol])
        pblock = scf_wfn.basis_projection(block_mat, dim_col, old_basis, new_basis)
        C_proj[:, cols] = np.asarray(pblock)

    # Hierarchical Gram-Schmidt + within-block Lowdin (Werner, H.-J.; Knowles, P. J.
    # J. Chem. Phys. 1985, 82, 5053, Sec. II.B): successive symmetric orthogonalization
    # within ordered subspaces, core > active > virtual. The order is mandatory --
    # correcting active against core first makes [core, active] jointly orthonormal,
    # which is what makes the virtual subtraction below exact.
    mints = core.MintsHelper(new_basis)
    S_new = np.asarray(mints.ao_overlap())

    # Active <- project out core, then in-block Lowdin.
    if Ncore > 0:
        core_cols = list(range(0, Ncore))
        C_core = C_proj[:, core_cols]
        overlap = C_core.T @ S_new @ C_proj[:, active_cols]
        C_proj[:, active_cols] -= C_core @ overlap
        C_blk = C_proj[:, active_cols].copy()
        T_blk = C_blk.T @ S_new @ C_blk
        eigvals, eigvecs = np.linalg.eigh(T_blk)
        eigvals = np.maximum(eigvals, 1e-10)
        T_mhalf = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        C_proj[:, active_cols] = C_blk @ T_mhalf

    # Virtual <- project out (core + active), then in-block Lowdin.
    if n_virt > 0:
        occ_act_cols = list(range(0, Ncore + n_act))
        virt_cols = list(range(Ncore + n_act, nmo))
        C_oa = C_proj[:, occ_act_cols]
        overlap = C_oa.T @ S_new @ C_proj[:, virt_cols]
        C_proj[:, virt_cols] -= C_oa @ overlap
        C_blk = C_proj[:, virt_cols].copy()
        T_blk = C_blk.T @ S_new @ C_blk
        eigvals, eigvecs = np.linalg.eigh(T_blk)
        eigvals = np.maximum(eigvals, 1e-10)
        T_mhalf = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        C_proj[:, virt_cols] = C_blk @ T_mhalf

    # Procrustes within the active block. Orthonormalizing the active block as a
    # whole (n_act x n_act) mixes orbitals across GVB pairs, so the reference is
    # built by Werner-projecting each pair's 2 columns separately, its per-pair 2x2
    # Lowdin preserving pair character. R = V U^T from M = C_act^T S C_ref =
    # U Sigma V^T is the closest unitary; unitary within the active subspace, it
    # leaves orthogonality to core and virtual intact.
    C_ref_act = np.zeros((nso_new, n_act))
    for p in range(n_pairs):
        i_bond = Ncore + p
        i_anti = Ncore + (n_act - 1 - p)
        cols = [i_bond] if i_bond == i_anti else [i_bond, i_anti]
        block_mat = core.Matrix.from_array(Ca_np[:, cols].copy())
        dim_col = core.Dimension([len(cols)])
        pblock = np.asarray(scf_wfn.basis_projection(block_mat, dim_col, old_basis, new_basis))
        for k, c in enumerate(cols):
            C_ref_act[:, c - Ncore] = pblock[:, k]

    C_g_act = C_proj[:, active_cols]
    M = C_g_act.T @ S_new @ C_ref_act
    U_svd, sigma, Vt_svd = np.linalg.svd(M)
    R_procrustes = Vt_svd.T @ U_svd.T
    C_proj[:, active_cols] = C_g_act @ R_procrustes

    if core.get_option("SCF", "REKS_REPORT_LEVEL") >= 4:
        max_offdiag = np.max(np.abs(R_procrustes - np.diag(np.diag(R_procrustes))))
        core.print_out(
            f"  REKS Procrustes: max|R_offdiag| = {max_offdiag:.6e} "
            f"sigma = [{' '.join(f'{s:.8f}' for s in sigma)}]\n")

    return core.Matrix.from_array(C_proj)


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

    def _sym_lowdin(block):
        T = block.T @ S_new @ block
        w, V = np.linalg.eigh(T)
        w = np.maximum(w, 1e-10)
        return block @ (V @ np.diag(1.0 / np.sqrt(w)) @ V.T)

    C_low = _sym_lowdin(C[:, :n_low])
    if n_low >= nmo:
        return core.Matrix.from_array(C_low)
    C_virt = C[:, n_low:]
    C_virt = C_virt - C_low @ (C_low.T @ S_new @ C_virt)
    C_virt = _sym_lowdin(C_virt)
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
    # REKS needs the full MO set (active virtuals carry occupation).
    old_is_reks = (old_wfn.name() == "REKS")

    Ca_in = old_wfn.Ca_subset("SO", "ALL")
    Cb_in = old_wfn.Cb_subset("SO", "ALL")
    # Rows of the saved orbitals must match the source basis as rebuilt under this run's PUREAM.
    if Ca_in.rowdim().sum() != old_wfn.basisset().nbf():
        raise ValidationError(
            f"GUESS READ: the saved orbitals have {Ca_in.rowdim().sum()} basis-function rows, but the "
            f"source basis rebuilt under this run's PUREAM has {old_wfn.basisset().nbf()}; the file "
            "was written with the other PUREAM setting. Use the PUREAM of the source calculation.")

    window = core.get_option('SCF', 'GUESS_ACTIVE_WINDOW')
    swaps = []
    if window:
        dest = scf_wfn.get_active_mo_indices()
        swaps = _window_to_swaps(window, dest, old_wfn.nalpha(), Ca_in.coldim()[0])
        _apply_mo_swaps(Ca_in, swaps)
        if Cb_in is not Ca_in:
            _apply_mo_swaps(Cb_in, swaps)
        core.print_out(f"  GUESS READ: active window {list(window)} -> MO columns {dest} "
                       f"(swaps {swaps})\n")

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
        core.print_out(f"  Reading orbitals from file {read_filename}, no projection.\n\n")
        pCa, pCb = Ca_in, Cb_in

    elif old_is_reks and same_basis_name and not same_geometry:
        core.print_out(
            f"  Reading orbitals from file {read_filename}, following orbitals to the new\n"
            "  geometry (diabatic transport: fixed MO coefficients + block Lowdin).\n\n")
        core.timer_on("REKS: guess geometry follow")
        n_low = scf_wfn.get_Ncore() + scf_wfn.n_active_orbitals()
        pCa = _geometry_follow_projection(Ca_in, scf_wfn, n_low)
        core.timer_off("REKS: guess geometry follow")
        pCb = pCa

    elif old_is_reks and same_geometry:
        # Pair-preserving Werner projection.
        core.print_out(
            f"  Reading orbitals from file {read_filename}, projecting to new basis.\n")
        core.print_out("  Computing basis projection from %s to %s\n\n" % (
            old_wfn.basisset().name(), scf_wfn.basisset().name()))
        core.timer_on("REKS: guess basis projection")
        pCa = _reks_block_basis_projection(Ca_in, old_wfn, scf_wfn)
        core.timer_off("REKS: guess basis projection")
        pCb = pCa

    elif old_is_reks:
        # Project at old geometry, then transport.
        core.print_out(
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
            core.print_out(
                f"  Reading orbitals from file {read_filename}, projecting to new basis.\n")
            core.print_out("  Computing basis projection from %s to %s\n\n" % (
                old_wfn.basisset().name(), scf_wfn.basisset().name()))
        else:
            core.print_out(
                f"  Reading orbitals from file {read_filename}, projecting to new geometry.\n")
            core.print_out(
                "  Same basis name but atoms moved; cross-geometry basis_projection\n"
                "  (Polly et al., Mol. Phys. 102, 2311 (2004)).\n\n")
        # Full MO set.
        noccpi_a = old_wfn.nmopi()
        noccpi_b = old_wfn.nmopi()
        pCa = scf_wfn.basis_projection(Ca_in, noccpi_a, old_wfn.basisset(), scf_wfn.basisset())
        pCb = scf_wfn.basis_projection(Cb_in, noccpi_b, old_wfn.basisset(), scf_wfn.basisset())

    scf_wfn.guess_Ca(pCa)
    scf_wfn.guess_Cb(pCb)

    # REKS -> REKS hot restart: transport FON / m-FON / epsilon.
    if old_is_reks:
        try:
            old_fon_mat = old_wfn.array_variable("REKS FON")
        except Exception:
            old_fon_mat = None
        if old_fon_mat is not None:
            try:
                old_n_e = int(round(old_wfn.scalar_variable("REKS N ACTIVE ELECTRONS")))
                old_n_o = int(round(old_wfn.scalar_variable("REKS N ACTIVE ORBITALS")))
                new_reks_spec = core.get_option("SCF", "REKS")
                new_n_e = int(round(new_reks_spec[0]))
                new_n_o = int(round(new_reks_spec[1]))
                if (old_n_e, old_n_o) == (new_n_e, new_n_o):
                    # FON transport is sector-major. Without a "REKS N SECTORS"
                    # scalar there is one sector 0 (unqualified names); sector
                    # s > 0 uses "REKS SECTOR s <tail>" names.
                    try:
                        n_sectors = int(round(old_wfn.scalar_variable("REKS N SECTORS")))
                    except Exception:
                        n_sectors = 1
                    if n_sectors < 1:
                        n_sectors = 1

                    for s in range(n_sectors):
                        sec_tag = "" if s == 0 else f"sector {s} "
                        try:
                            sec_fon = old_wfn.array_variable(_reks_sector_psivar(s, "REKS FON"))
                        except Exception:
                            sec_fon = None
                        if sec_fon is not None:
                            scf_wfn.guess_fon(sec_fon, s)
                            if core.get_option("SCF", "REKS_REPORT_LEVEL") >= 4:
                                fon_flat = sec_fon.to_array().flatten().tolist()
                                core.print_out(
                                    f"  REKS READ: transporting {sec_tag}FON {fon_flat} "
                                    f"from saved wavefunction\n")
                        # Higher FON generations (m, u, v, w), restored if present.
                        for gen, name in ((1, "REKS M_FON"), (2, "REKS U_FON"),
                                          (3, "REKS V_FON"), (4, "REKS W_FON")):
                            try:
                                upper_mat = old_wfn.array_variable(_reks_sector_psivar(s, name))
                            except Exception:
                                upper_mat = None
                            if upper_mat is not None:
                                scf_wfn.guess_fon_upper(gen, upper_mat, s)
                                if core.get_option("SCF", "REKS_REPORT_LEVEL") >= 4:
                                    upper_flat = upper_mat.to_array().flatten().tolist()
                                    core.print_out(
                                        f"  REKS READ: transporting {sec_tag}{name} {upper_flat} "
                                        f"from saved wavefunction\n")
                else:
                    core.print_out(
                        f"  REKS READ: active space mismatch "
                        f"({old_n_e},{old_n_o}) -> ({new_n_e},{new_n_o}); "
                        f"FON not restored, falling back to default\n")
            except Exception as _fon_err:
                core.print_out(
                    f"  REKS READ: FON metadata missing ({_fon_err}); "
                    f"falling back to default\n")
        else:
            core.print_out(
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
    n_e = int(round(old_wfn.scalar_variable("REKS N ACTIVE ELECTRONS")))
    old_ncore = (old_wfn.nalpha() + old_wfn.nbeta() - n_e) // 2
    old_act = list(range(old_ncore, old_ncore + int(round(old_wfn.scalar_variable("REKS N ACTIVE ORBITALS")))))
    if len(old_act) != len(act) or G.shape != (len(act), len(act)):
        core.print_out("  REKS READ: SI-state polarizer not transported (another active space)\n")
        return

    S12 = np.asarray(core.MintsHelper(old_wfn.basisset()).ao_overlap(old_wfn.basisset(), scf_wfn.basisset()).np)
    C_old = np.asarray(old_wfn.Ca_subset("SO", "ALL").np)[:, old_act]
    M = C_old.T @ S12 @ np.asarray(Ca_guess.np)[:, act]
    if not swaps and all(int(np.argmax(np.abs(M[i]))) == i and M[i, i] > 0.0 for i in range(len(act))):
        scf_wfn.guess_env_state(core.Matrix.from_array(G), vec, meta, True)
        core.print_out("  REKS READ: SI-state polarizer transported (active density, SI vector)\n")
        return

    span = float(np.linalg.svd(M, compute_uv=False).min())
    first = span >= _ENV_STATE_SPAN_MIN
    scf_wfn.guess_env_state(core.Matrix.from_array(M.T @ G @ M), None, meta, first)
    reason = "GUESS_ACTIVE_WINDOW" if swaps else "the guess active orbitals do not continue the saved ones"
    core.print_out(f"  REKS READ: SI-state polarizer transported as its density projected on the guess active "
                   f"orbitals ({reason}; smallest active overlap singular value {span:.6f}: "
                   f"{'first polarizer' if first else 'reference of the selection only'}); SI vector dropped\n")


def missing_restart_error(name, read_filename):
    """Build the ValidationError for a REKS GUESS READ without a saved wavefunction."""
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
        "# C. Psithon input deck\n"
        "    set guess sad\n"
        f"    energy('{name}')\n"
        "    set guess read\n"
        f"    energy('{name}')\n"
        "\n"
        "# D. optimization from the file saved in B\n"
        f"    psi4.optimize('{name}', restart_file='orbitals.npy')\n"
        "\n"
        "# Tip. Choose the guess MOs that fill the active space, in column order\n"
        "    psi4.set_options({'guess_active_window': ['HOMO', 'LUMO+1']})")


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


def clear_guess_active_window(caller):
    """Clear the SCF READ-guess active window, GUESS_ACTIVE_WINDOW.

    It is a one-time permutation applied on GUESS=READ; left set, it
    re-permutes already-ordered orbitals and flip-flops the active space at
    every findif point. A single analytic computation reads the restart file
    once and keeps it.
    """
    if core.get_global_option('GUESS_ACTIVE_WINDOW'):
        core.print_out(f"  {caller}: clearing SCF GUESS_ACTIVE_WINDOW "
                       "(orbitals are reused already-ordered each point).\n")
        core.set_local_option('SCF', 'GUESS_ACTIVE_WINDOW', [])
