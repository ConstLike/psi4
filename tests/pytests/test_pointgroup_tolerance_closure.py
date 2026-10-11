import itertools

import numpy as np
import pytest

import psi4
from psi4.driver import qcdb
from psi4.driver.qcdb.libmintspointgrp import PointGroups

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

# Atom 1.6e-9 / 4.8e-9 bohr off the z axis: sigma_xz and sigma_yz pass the 1e-8 test, C2_z (twice the
# offset from the axis) does not, so the passing operations {sigma_xz, sigma_yz} are no group.
NEAR_AXIS = [1.6e-9, -4.8e-9, -1.3712443861]
GROUPS = list(PointGroups.values())


def _qcdb_bits(elem, xyz):
    mol = qcdb.Molecule.from_arrays(elem=elem, geom=np.ravel(xyz), units="Bohr", fix_com=True,
                                    fix_orientation=True, fix_symmetry="c1")
    return mol.find_highest_point_group().bits()


def _core_bits(elem, xyz):
    mol = psi4.core.Molecule.from_arrays(elem=elem, geom=np.ravel(xyz), units="Bohr", fix_com=True,
                                         fix_orientation=True, fix_symmetry="c1")
    mol.update_geometry()
    return mol.find_highest_point_group().bits()


@pytest.mark.parametrize("bits", [_qcdb_bits, _core_bits], ids=["qcdb", "core"])
def test_near_axis_atom_largest_subgroup(bits):
    assert bits(["C"], [NEAR_AXIS]) == PointGroups["CsY"]


@pytest.mark.parametrize("bits", [_qcdb_bits, _core_bits], ids=["qcdb", "core"])
def test_on_axis_atom_unchanged(bits):
    assert bits(["C"], [[0.0, 0.0, -1.3712443861]]) == PointGroups["C2vZ"]
    assert bits(["C"], [[0.0, 0.0, 0.0]]) == PointGroups["D2h"]


@pytest.mark.parametrize("bits", [_qcdb_bits, _core_bits], ids=["qcdb", "core"])
def test_offsets_around_tolerance_give_groups(bits):
    mags = [0.0, 2.5e-9, 5e-9, 7.0710678e-9, 9.9e-9, 1e-8, 2e-8]
    for centre in [(0, 0, 0), (0, 0, 1.37), (1.1, 0.7, 0)]:
        for d in itertools.product(mags, repeat=3):
            assert bits(["C"], [np.add(centre, d)]) in GROUPS


def test_basis_build_near_axis_molecule():
    mol = psi4.core.Molecule.from_arrays(
        elem=["C", "C", "H", "H", "H", "H"],
        geom=[0.0, 0.0, 1.3712443861, *NEAR_AXIS, 1.7, 0.0, 2.45, -1.7, 0.0, 2.45, 0.0, 1.7, -2.45, 0.0, -1.7,
              -2.45],
        units="Bohr", fix_com=True, fix_orientation=True, fix_symmetry="c1")
    mol.update_geometry()
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "6-31G(d)")
    assert basis.nbf() == 38
