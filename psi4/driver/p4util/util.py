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
"""Module with utility functions for use in input files."""

__all__ = [
    "copy_file_to_scratch",
    "copy_file_from_scratch",
    "cubeprop",
    "get_memory",
    "libint2_configuration",
    "libint2_print_out",
    "oeprop",
    "set_memory",
]

import itertools
import os
import re
from typing import Dict, List, Tuple, Union

import numpy as np

from psi4 import core

from .exceptions import ValidationError
from .optproc import OptionsStateCM
from .prop_util import *
from .python_helpers import (_reks_ssr_array, _reks_ssr_cassettes, _reks_ssr_core_active, _reks_state_label,
                             _ssr_cassette_name, _ssr_pair_name, _ssr_root_name)


def oeprop(wfn: core.Wavefunction, *args: List[str], **kwargs):
    """Evaluate one-electron properties.

    :returns: None

    :param wfn: set of molecule, basis, orbitals from which to compute properties

    :param args:

        Arbitrary-number of properties to be computed from *wfn*.
        See :ref:`Available One-Electron Properties <table:oe_features>`.

    :type title: str
    :param title: label prepended to all psivars computed

    :examples:

    >>> # [1] Moments with specific label
    >>> E, wfn = energy('hf', return_wfn=True)
    >>> oeprop(wfn, 'DIPOLE', 'QUADRUPOLE', title='H3O+ SCF')

    """
    oe = core.OEProp(wfn)
    if 'title' in kwargs:
        oe.set_title(kwargs['title'])
    for prop in args:
        oe.add(prop.upper())

        # If we're doing MBIS, we want the free-atom volumes
        # in order to compute volume ratios,
        # but only if we're calling oeprop as the whole molecule
        free_atom = kwargs.get('free_atom',False)
        if "MBIS_VOLUME_RATIOS" in prop.upper() and not free_atom:
            core.print_out("  Computing free-atom volumes\n")
            free_atom_volumes(wfn)

    oe.compute()


# CUBEPROP_TASKS values evaluated from the SI-REKS (SSR) state data of the wavefunction.
_SSR_CUBE_TASKS = ("SSR_DENSITIES", "SSR_DIFFERENCE_DENSITIES", "SSR_TRANSITION_DENSITIES", "SSR_NTOS",
                   "SSR_NDOS", "SSR_ATTACHMENT_DETACHMENT")

# SSR_NTOS writes the hole/particle pairs of I -> J whose weight w_k is at least this.
_SSR_NTO_CUBE_MIN_WEIGHT = 0.1

# SSR_NDOS writes the natural difference orbitals of I -> J with |lambda| at least this.
_SSR_NDO_CUBE_MIN_EIGENVALUE = 0.1


def cubeprop(wfn: core.Wavefunction, **kwargs):
    """Evaluate properties on a grid and generate cube files.

    .. versionadded:: 0.5
       *wfn* parameter passed explicitly

    :returns: None

    :param wfn: set of molecule, basis, orbitals from which to generate cube files

    :examples:

    >>> # [1] Cube files for all orbitals
    >>> E, wfn = energy('b3lyp', return_wfn=True)
    >>> cubeprop(wfn)

    >>> # [2] Cube files for density (alpha, beta, total, spin) and four orbitals
    >>> #     (two alpha, two beta)
    >>> set cubeprop_tasks ['orbitals', 'density']
    >>> set cubeprop_orbitals [5, 6, -5, -6]
    >>> E, wfn = energy('scf', return_wfn=True)
    >>> cubeprop(wfn)

    >>> # [3] SI-REKS state densities and natural transition orbitals of every state pair
    >>> set cubeprop_tasks ['ssr_densities', 'ssr_ntos']
    >>> E, wfn = energy('bhhlyp', return_wfn=True)
    >>> cubeprop(wfn)

    """
    # By default compute the orbitals
    if not core.has_global_option_changed('CUBEPROP_TASKS'):
        core.set_global_option('CUBEPROP_TASKS', ['ORBITALS'])

    tasks = core.get_global_option('CUBEPROP_TASKS')
    ssr_tasks = [t for t in tasks if t in _SSR_CUBE_TASKS]
    cp = core.CubeProperties(wfn)
    if not ssr_tasks:
        cp.compute_properties()
        return

    cassettes = _reks_ssr_cassettes(wfn)
    if not cassettes:
        raise ValidationError(f"CUBEPROP_TASKS {ssr_tasks} need an SI-REKS wavefunction with SSR state data "
                              "(reference REKS with SI_REKS_CONFIGS and SI_REKS_STORE_STATES > 0).")

    # CubeProperties rejects unknown tasks: the stock tasks run with SSR_* removed.
    with OptionsStateCM(['CUBEPROP_TASKS']):
        core.set_global_option('CUBEPROP_TASKS', [t for t in tasks if t not in _SSR_CUBE_TASKS])
        cp.compute_properties()
    _cubeprop_ssr(wfn, cp, ssr_tasks, cassettes)


def _cubeprop_ssr(wfn: core.Wavefunction, cp: core.CubeProperties, tasks: List[str],
                  cassettes: List[Tuple[int, int]]):
    """Cube files of the SSR_* *tasks* for every SI cassette (e, stored states n_rep) of
    *cassettes* on *wfn* and each stored state k of the cassette, from the active 1-RDMs
    rho^(IJ) (rows I * n_rep + J of "SSR ACTIVE 1-RDMS (IN CASSETTE e)") over the cassette's
    orbitals C = [C_core | C_act] ("SA-REKS ORBITALS", "REKS INACTIVE ORBITALS"):

    - SSR_DENSITIES: D_k = 2 C_core C_core^T + C_act rho^(kk) C_act^T,
      ``SSR_D_<k>_cassette<e>``, and the relaxed density P^r of every
      "SSR ROOT k (IN CASSETTE e) RELAXED DENSITY" of every SI cassette e,
      ``SSR_D_<k>_relaxed_cassette<e>``;
    - SSR_DIFFERENCE_DENSITIES: D_k - D_0 = C_act (rho^(kk) - rho^(00)) C_act^T,
      ``SSR_DD_<k>-<0>_cassette<e>``;
    - SSR_TRANSITION_DENSITIES: symmetric part of C_act rho^(IJ) C_act^T for every pair
      I < J, ``SSR_TD_<I>-<J>_cassette<e>``;
    - SSR_NTOS: hole and particle orbitals of every pair I < J with weight at least
      _SSR_NTO_CUBE_MIN_WEIGHT, ``SSR_NTO_<I>-<J>_cassette<e>_<i>_hole<n>`` /
      ``..._particle<n>``;
    - SSR_NDOS: natural difference orbitals of rho^(JJ) - rho^(II) with |lambda| at least
      _SSR_NDO_CUBE_MIN_EIGENVALUE, ``SSR_NDO_<I>-<J>_cassette<e>_<i>_detach<n>``
      (the n-th most negative lambda) / ``..._attach<n>`` (the n-th most positive);
    - SSR_ATTACHMENT_DETACHMENT: A = C_act V diag(max(lambda, 0)) V^T C_act^T and
      D = C_act V diag(max(-lambda, 0)) V^T C_act^T, ``SSR_ATT_<I>-<J>_cassette<e>`` /
      ``SSR_DET_<I>-<J>_cassette<e>``, from the AO NDOs C_act V.

    Pair rows follow I = 0, 1, ... with J = I + 1, ..., n_rep - 1 (the C++ si_pair_index
    order) over the n_rep = "SSR STORED STATES (IN CASSETTE e)" stored states. ``<k>`` is
    the state label of 0-based root k: S<k> in a singlet cassette, T<k+1>, Q<k+1>, ...
    otherwise (entry e of "SSR CASSETTE 2S"). The densities need SI_REKS_ANALYSIS
    DENSITIES, SSR_NTOS needs NTO, SSR_NDOS and SSR_ATTACHMENT_DETACHMENT need EXCITON; a
    missing array is an error.
    """
    def density(D, key):
        cp.compute_density(core.Matrix.from_array(D), key)

    for e, n_rep in cassettes:
        pair = lambda I, J, prop: _ssr_pair_name(e, I, J, prop)
        lab = lambda k: _reks_state_label(wfn, e, k)
        C_core, C_act = _reks_ssr_core_active(wfn, e)
        n_act = C_act.shape[1]
        pairs = list(itertools.combinations(range(n_rep), 2))
        if {"SSR_DENSITIES", "SSR_DIFFERENCE_DENSITIES", "SSR_TRANSITION_DENSITIES"} & set(tasks):
            rho_adiab = _reks_ssr_array(wfn, _ssr_cassette_name("SSR ACTIVE 1-RDMS", e), "DENSITIES")
            rho = [rho_adiab[k * n_rep + k].reshape(n_act, n_act) for k in range(n_rep)]

        if "SSR_DENSITIES" in tasks:
            D_core = 2.0 * C_core @ C_core.T
            for k in range(n_rep):
                density(D_core + C_act @ rho[k] @ C_act.T, f"SSR_D_{lab(k)}_cassette{e}")

        if "SSR_DIFFERENCE_DENSITIES" in tasks:
            for k in range(1, n_rep):
                density(C_act @ (rho[k] - rho[0]) @ C_act.T, f"SSR_DD_{lab(k)}-{lab(0)}_cassette{e}")

        if "SSR_TRANSITION_DENSITIES" in tasks:
            for I, J in pairs:
                T = C_act @ rho_adiab[I * n_rep + J].reshape(n_act, n_act) @ C_act.T
                density(0.5 * (T + T.T), f"SSR_TD_{lab(I)}-{lab(J)}_cassette{e}")

        if "SSR_NTOS" in tasks and pairs:
            weights = _reks_ssr_array(wfn, _ssr_cassette_name("SSR NTO WEIGHTS", e), "NTO")
            for t, (I, J) in enumerate(pairs):
                lead = np.flatnonzero(weights[t] >= _SSR_NTO_CUBE_MIN_WEIGHT)
                if lead.size == 0:
                    continue
                holes = wfn.array_variable(pair(I, J, "NTO HOLES")).np[:, lead]
                particles = wfn.array_variable(pair(I, J, "NTO PARTICLES")).np[:, lead]
                labels = [f"hole{n + 1}" for n in lead] + [f"particle{n + 1}" for n in lead]
                cp.compute_orbitals(core.Matrix.from_array(np.hstack((holes, particles))),
                                    list(range(2 * lead.size)), labels, f"SSR_NTO_{lab(I)}-{lab(J)}_cassette{e}")

        ndo_tasks = {"SSR_NDOS", "SSR_ATTACHMENT_DETACHMENT"} & set(tasks)
        if ndo_tasks and pairs:
            eigenvalues = _reks_ssr_array(wfn, _ssr_cassette_name("SSR DIFFERENCE DENSITY EIGENVALUES", e), "EXCITON")
            for t, (I, J) in enumerate(pairs):
                lam = eigenvalues[t]
                ndo = wfn.array_variable(pair(I, J, "NDO")).np
                if "SSR_ATTACHMENT_DETACHMENT" in ndo_tasks:
                    density((ndo * np.maximum(lam, 0.0)) @ ndo.T, f"SSR_ATT_{lab(I)}-{lab(J)}_cassette{e}")
                    density((ndo * np.maximum(-lam, 0.0)) @ ndo.T, f"SSR_DET_{lab(I)}-{lab(J)}_cassette{e}")
                if "SSR_NDOS" not in ndo_tasks:
                    continue
                # lam ascending: detach<n> = column n - 1, attach<n> = column N - n.
                detach = np.flatnonzero(lam <= -_SSR_NDO_CUBE_MIN_EIGENVALUE)
                attach = np.flatnonzero(lam >= _SSR_NDO_CUBE_MIN_EIGENVALUE)[::-1]
                if detach.size + attach.size == 0:
                    continue
                labels = ([f"detach{n + 1}" for n in range(detach.size)] +
                          [f"attach{n + 1}" for n in range(attach.size)])
                cp.compute_orbitals(core.Matrix.from_array(ndo[:, np.concatenate((detach, attach))]),
                                    list(range(len(labels))), labels, f"SSR_NDO_{lab(I)}-{lab(J)}_cassette{e}")

    if "SSR_DENSITIES" in tasks:
        for e in wfn.si_list():
            for k in range(wfn.si("SSR TOTAL ENERGIES", e).np.size):
                key = _ssr_root_name(e, k, "RELAXED DENSITY")
                if wfn.has_array_variable(key):
                    density(wfn.array_variable(key).np,
                            f"SSR_D_{_reks_state_label(wfn, e, k)}_relaxed_cassette{e}")


def set_memory(inputval: Union[str, int, float], execute: bool = True, quiet: bool = False) -> int:
    """Reset the total memory allocation.

    Parameters
    ----------
    inputval
        Memory value. An Integer or float is taken literally as bytes to be set.
        A string is taken as a unit-containing value (e.g., 30 mb), which is
        case-insensitive.
    execute
        When False, interpret *inputval* without setting in Psi4 core.
    quiet
        When True, do not print to the output file.

    Returns
    -------
    int
        Number of bytes of memory set.

    Raises
    ------
    ValidationError
        When <500MiB or disallowed type or misformatted.

    Examples
    --------

    >>> # [1] Passing absolute number of bytes
    >>> psi4.set_memory(600000000)
    >>> psi4.get_memory()
    Out[1]: 600000000L

    >>> # [2] Passing memory value as string with units
    >>> psi4.set_memory('30 GB')
    >>> psi4.get_memory()
    Out[2]: 30000000000L

    >>> # Good examples
    >>> psi4.set_memory(800000000)        # 800000000
    >>> psi4.set_memory(2004088624.9)     # 2004088624
    >>> psi4.set_memory(1.0e9)            # 1000000000
    >>> psi4.set_memory('600 mb')         # 600000000
    >>> psi4.set_memory('600.0 MiB')      # 629145600
    >>> psi4.set_memory('.6 Gb')          # 600000000
    >>> psi4.set_memory(' 100000000kB ')  # 100000000000
    >>> psi4.set_memory('2 eb')           # 2000000000000000000

    >>> # Bad examples
    >>> psi4.set_memory({})         # odd type
    >>> psi4.set_memory('')         # no info
    >>> psi4.set_memory("8 dimms")  # unacceptable units
    >>> psi4.set_memory("1e5 gb")   # string w/ exponent
    >>> psi4.set_memory("5e5")      # string w/o units
    >>> psi4.set_memory(2000)       # mem too small
    >>> psi4.set_memory(-5e5)       # negative (and too small)

    """
    # Handle memory given in bytes directly (int or float)
    if isinstance(inputval, (int, float)):
        val = inputval
        units = ''
    # Handle memory given as a string
    elif isinstance(inputval, str):
        memory_string = re.compile(r'^\s*(\d*\.?\d+)\s*([KMGTPBE]i?B)\s*$', re.IGNORECASE)
        matchobj = re.search(memory_string, inputval)
        if matchobj:
            val = float(matchobj.group(1))
            units = matchobj.group(2)
        else:
            raise ValidationError("""Invalid memory specification: {}. Try 5e9 or '5 gb'.""".format(repr(inputval)))
    else:
        raise ValidationError("""Invalid type {} in memory specification: {}. Try 5e9 or '5 gb'.""".format(
            type(inputval), repr(inputval)))

    # Units decimal or binary?
    multiplier = 1000
    if "i" in units.lower():
        multiplier = 1024
        units = units.lower().replace("i", "").upper()

    # Build conversion factor, convert units
    unit_list = ["", "KB", "MB", "GB", "TB", "PB", "EB"]
    mult = 1
    for unit in unit_list:
        if units.upper() == unit:
            break
        mult *= multiplier

    memory_amount = int(val * mult)

    # Check minimum memory requirement
    min_mem_allowed = 262144000
    if memory_amount < min_mem_allowed:
        raise ValidationError(
            """set_memory(): Requested {:.3} MiB ({:.3} MB); minimum 250 MiB (263 MB). Please, sir, I want some more."""
            .format(memory_amount / 1024**2, memory_amount / 1000**2))

    if execute:
        core.set_memory_bytes(memory_amount, quiet)
    return memory_amount


def get_memory() -> int:
    """Return the total memory allocation in bytes."""
    return core.get_memory()


def copy_file_to_scratch(filename: str, prefix: str, namespace: str, unit: int, move: bool = False):
    """Move a file into scratch following the naming convention.

    Parameters
    ----------
    filename
        Full path to file.
    prefix
        Computation prefix, usually 'psi'.
    namespace
        Context namespace, usually molecule name.
    unit
        Unit number, e.g. 32.
    move
        Whether to copy (default) or move?

    Examples
    --------

    >>> # Assume PID is 12345 and SCRATCH is /scratch/parrish/
    >>> copy_file_to_scratch('temp', 'psi', 'h2o', 32):
    Out[1]:  -cp ./temp /scratch/parrish/psi.12345.h2o.32
    >>> copy_file_to_scratch('/tmp/temp', 'psi', 'h2o', 32):
    Out[2]:  -cp /tmp/temp /scratch/parrish/psi.12345.h2o.32
    >>> copy_file_to_scratch('/tmp/temp', 'psi', '', 32):
    Out[3]:  -cp /tmp/temp /scratch/parrish/psi.12345.32
    >>> copy_file_to_scratch('/tmp/temp', 'psi', '', 32, True):
    Out[4]:  -mv /tmp/temp /scratch/parrish/psi.12345.32

    """
    pid = str(os.getpid())
    scratch = core.IOManager.shared_object().get_file_path(int(unit))

    cp = '/bin/cp'
    if move:
        cp = '/bin/mv'

    unit = str(unit)

    target = ''
    target += prefix
    target += '.'
    target += pid
    if len(namespace):
        target += '.'
        target += namespace
    target += '.'
    target += unit

    command = ('%s %s %s/%s' % (cp, filename, scratch, target))

    os.system(command)


def copy_file_from_scratch(filename: str, prefix: str, namespace: str, unit: int, move: bool = False):
    """Move a file out of scratch following the naming convention.

    Parameters
    ----------

    filename
        Full path to target file.
    prefix
        Computation prefix, usually 'psi'.
    namespace
        Context namespace, usually molecule name.
    unit
        Unit number, e.g. 32
    move
        Whether to copy (default) or move?

    Examples
    --------

    >>> # Assume PID is 12345 and SCRATCH is /scratch/parrish/
    >>> copy_file_to_scratch('temp', 'psi', 'h2o', 32):
    Out[1]:  -cp /scratch/parrish/psi.12345.h2o.32 .temp
    >>> copy_file_to_scratch('/tmp/temp', 'psi', 'h2o', 32):
    Out[2]:  -cp /scratch/parrish/psi.12345.h2o.32 /tmp/temp
    >>> copy_file_to_scratch('/tmp/temp', 'psi', '', 32):
    Out[3]:  -cp /scratch/parrish/psi.12345.32 /tmp/temp
    >>> copy_file_to_scratch('/tmp/temp', 'psi', '', 32, True):
    Out[4]:  -mv /scratch/parrish/psi.12345.32 /tmp/temp

    """

    pid = str(os.getpid())
    scratch = core.IOManager.shared_object().get_file_path(int(unit))

    cp = '/bin/cp'
    if move:
        cp = '/bin/mv'

    unit = str(unit)

    target = ''
    target += prefix
    target += '.'
    target += pid
    if len(namespace):
        target += '.'
        target += namespace
    target += '.'
    target += unit

    command = ('%s %s/%s %s' % (cp, scratch, target, filename))

    os.system(command)


def libint2_configuration() -> Dict[str, List[int]]:
    """Returns information on integral classes, derivatives, and AM from currently linked Libint2.

    Returns
    -------
    Dictionary of integrals classes with values an array of max angular momentum per derivative level.
    Usual configuration returns:
        `{'eri': [5, 4, 3], 'eri2': [6, 5, 4], 'eri3': [6, 5, 4], 'onebody': [6, 5, 4]}`

    """
    if "eri_c4_d0_l2" in core._libint2_configuration():
        return _l2_config_style_eri_c4()
    elif "eri_dddd_d0" in core._libint2_configuration():
        return _l2_config_style_eri_llll()


def _l2_config_style_eri_llll():
    skel = {"onebody_": [], "eri_c4_": [], "eri_c3_": [], "eri_c2_": []}
    skel_re = {"onebody_": r"onebody_\w_d\d", "eri_c4_": r"eri_\w..._d\d", "eri_c3_":  r"eri_\w.._d\d", "eri_c2_": r"eri_\w._d\d"}

    amstr = "SPDFGHIKLMNOQRTUVWXYZ"
    libint2_configuration = core._libint2_configuration()

    for k, v in skel_re.items():
        t = re.findall(v, libint2_configuration)
        skel[k] = t

    for cat in list(skel.keys()):
        der_max_store = []
        for der in ["d0", "d1", "d2"]:
            lmax = -1
            for itm2 in skel[cat]:
                if itm2.endswith(der):
                    lmax = max(amstr.index(itm2[-4].upper()), lmax)
            der_max_store.append(None if lmax == -1 else lmax)
        skel[cat] = der_max_store

    # rename keys from components
    skel["onebody"] = skel.pop("onebody_")
    skel["eri"] = skel.pop("eri_c4_")
    skel["eri3"] = skel.pop("eri_c3_")
    skel["eri2"] = skel.pop("eri_c2_")
    return skel


def _l2_config_style_eri_c4():
    skel = {"onebody_": [], "eri_c4_": [], "eri_c3_": [], "eri_c2_": []}

    for itm in core._libint2_configuration().split(";"):
        for cat in list(skel.keys()):
            if itm.startswith(cat):
                skel[cat].append(itm[len(cat):])

    for cat in list(skel.keys()):
        der_max_store = []
        for der in ["d0_l", "d1_l", "d2_l"]:
            lmax = -1
            for itm2 in skel[cat]:
                if itm2.startswith(der):
                    lmax = max(int(itm2[len(der):]), lmax)
            der_max_store.append(None if lmax == -1 else lmax)
        skel[cat] = der_max_store

    # rename keys from components
    skel["onebody"] = skel.pop("onebody_")
    skel["eri"] = skel.pop("eri_c4_")
    skel["eri3"] = skel.pop("eri_c3_")
    skel["eri2"] = skel.pop("eri_c2_")
    return skel


def libint2_print_out() -> None:
    ams = libint2_configuration()
    core.print_out("   => Libint2 <=\n\n");
    # when L2 is pure cmake core.print_out(core.libint2_citation());

    core.print_out(f"    Primary   basis highest AM E, G, H:  {', '.join(('-' if d is None else str(d)) for d in ams['eri'])}\n")
    core.print_out(f"    Auxiliary basis highest AM E, G, H:  {', '.join(('-' if d is None else str(d)) for d in ams['eri3'])}\n")
    core.print_out(f"    Onebody   basis highest AM E, G, H:  {', '.join(('-' if d is None else str(d)) for d in ams['onebody'])}\n")
    # excluding sph_emultipole
    core.print_out(f"    Solid Harmonics ordering:            {core.libint2_solid_harmonics_ordering()}\n")

