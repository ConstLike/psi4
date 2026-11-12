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
"""Environment terms polarized by the density: the ``environment=`` keyword of the drivers.

``environment`` is a list; an element is one of

* ``{"sites": (N, 3) [a0], "response": (N, N) or (N,), "potential": (N,), "name": str}`` -- sites with a
  linear charge response to the electrostatic potential of the molecule, ``q = -R phi``, ``U = q.phi / 2``
  (:class:`psi4.core.ResponseSites`); ``potential`` (static potential at the sites) and ``name`` are optional;
* ``{"name": str, "potential": f, "kernel": f, "vertical_kernel": f, "gradient": f}`` or a
  :class:`psi4.core.EnvironmentTerm` -- a term given by its functions of the total AO density
  (:class:`psi4.core.Matrix` in and out); all but ``name`` and ``potential`` are optional;
* ``str`` -- the registry key of a term of the second kind.

Keywords of a task are copied and serialized, so only data travels in them: a term given by functions is
kept in the registry of the process and travels as its key.

"""

__all__ = [
    "add_terms",
    "register_callables",
    "reference_terms",
    "reference_names",
    "scoped_registry",
]

import functools
import itertools
from typing import Callable, Dict, List, Tuple

import numpy as np

from psi4 import core

from .p4util.exceptions import ValidationError

_registry: Dict[str, core.EnvironmentTerm] = {}
_serial = itertools.count()
# Name of a response sites element given without one.
_sites_name = "RESPONSE SITES"


def _is_sites(item) -> bool:
    return isinstance(item, dict) and "sites" in item


def _term_of_callables(item) -> core.EnvironmentTerm:
    if isinstance(item, core.EnvironmentTerm):
        return item
    if not (isinstance(item, dict) and "name" in item and callable(item.get("potential"))):
        raise ValidationError(
            "environment: an element is {'sites': ..., 'response': ...}, "
            f"{{'name': ..., 'potential': callable, ...}} or a psi4.core.EnvironmentTerm, not {item!r}")
    unknown = set(item) - {"name", "potential", "kernel", "vertical_kernel", "gradient"}
    if unknown:
        raise ValidationError(f"environment: unknown key(s) {sorted(unknown)} in the term {item['name']}")
    return core.EnvironmentTerm(item["name"], item["potential"], item.get("kernel"), item.get("vertical_kernel"),
                                item.get("gradient"))


def _term_of_sites(item: Dict, basisset: core.BasisSet) -> core.EnvironmentTerm:
    unknown = set(item) - {"name", "sites", "response", "potential"}
    if unknown:
        raise ValidationError(f"environment: unknown key(s) {sorted(unknown)} in a response sites element")
    if "response" not in item:
        raise ValidationError("environment: a response sites element needs 'response'")
    sites = np.array(item["sites"], dtype=float)
    if sites.ndim != 2 or sites.shape[1] != 3:
        raise ValidationError(f"environment: 'sites' must have the shape (N, 3), not {sites.shape}")
    nsite = sites.shape[0]
    response = np.array(item["response"], dtype=float)
    if response.shape == (nsite, ):
        response = response.reshape(nsite, 1)
    elif response.shape != (nsite, nsite):
        raise ValidationError(f"environment: 'response' must have the shape (N, N) or (N,), not {response.shape}")
    potential = None
    if item.get("potential") is not None:
        potential = np.array(item["potential"], dtype=float)
        if potential.shape != (nsite, ):
            raise ValidationError(f"environment: 'potential' must have the shape (N,), not {potential.shape}")
        potential = core.Vector.from_array(potential)
    return core.ResponseSites(item.get("name", _sites_name), core.Matrix.from_array(sites),
                              core.Matrix.from_array(response), potential).term(basisset)


def _as_list(environment) -> List:
    if not isinstance(environment, (list, tuple)):
        raise ValidationError(f"environment: a list of terms is expected, not {type(environment).__name__}")
    return list(environment)


def reference_terms(kwargs: Dict) -> List[Tuple[str, bool, bool]]:
    """(name, has kernel, has gradient) of the environment terms of the reference of a calculation with the
    driver keywords `kwargs`: those of the reference wavefunction given in them, else those the SCF would
    build -- the ``environment`` keyword and the library solvents switched on. No term is built."""
    if kwargs.get("ref_wfn") is not None:
        return [(term.name, term.kernel is not None, term.gradient is not None)
                for term in kwargs["ref_wfn"].environment()]
    terms = []
    environment = kwargs.get("environment")
    for item in ([] if environment is None else _as_list(environment)):
        if _is_sites(item):
            terms.append((item.get("name", _sites_name), True, True))
            continue
        if isinstance(item, str):
            if item not in _registry:
                # add_terms reports the missing key when the SCF builds the list
                terms.append((item.rsplit(" #", 1)[0], True, True))
                continue
            term = _registry[item]
        else:
            term = _term_of_callables(item)
        terms.append((term.name, term.kernel is not None, term.gradient is not None))
    # The library solvents have a response kernel and no nuclear derivative.
    terms += [(name, True, False) for option, name in (("PCM", "PCM POLARIZATION"), ("DDX", "DD SOLVATION"),
                                                        ("PE", "PE")) if core.get_option("SCF", option)]
    return terms


def reference_names(kwargs: Dict) -> List[str]:
    """Names of the environment terms of :func:`reference_terms`."""
    return [name for name, _, _ in reference_terms(kwargs)]


def register_callables(environment: List) -> List:
    """Returns ``environment`` with every term given by functions replaced by its key in the registry of
    the process; data elements and keys pass unchanged."""
    items = []
    for item in _as_list(environment):
        if isinstance(item, str) or _is_sites(item):
            items.append(item)
            continue
        term = _term_of_callables(item)
        key = f"{term.name} #{next(_serial)}"
        _registry[key] = term
        items.append(key)
    return items


def scoped_registry(driver_function: Callable) -> Callable:
    """Decorator of a driver function: the terms registered during its call leave the registry with it."""

    @functools.wraps(driver_function)
    def wrapper(*args, **kwargs):
        present = set(_registry)
        try:
            return driver_function(*args, **kwargs)
        finally:
            for key in set(_registry) - present:
                del _registry[key]

    return wrapper


def add_terms(environment: List, wfn: core.Wavefunction):
    """Appends the terms of the ``environment`` keyword to the environment list of ``wfn``."""
    for item in _as_list(environment):
        if isinstance(item, str):
            if item not in _registry:
                raise ValidationError(
                    f"environment: the term {item.rsplit(' #', 1)[0]} (key '{item}') is not in the registry of "
                    "this process; a term given by functions cannot run in another process.")
            term = _registry[item]
        elif _is_sites(item):
            term = _term_of_sites(item, wfn.basisset())
        else:
            term = _term_of_callables(item)
        wfn.add_environment(term)
        core.print_out(f"  Environment term polarized by the density: {term.name}\n")
