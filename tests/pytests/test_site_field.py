"""
Solid-harmonic unit of the far field of psi4.core site passes (SiteField), psi4.core.site_field_selftest():
    addition     1/|b - a| = sum_lm conj(R_lm(a)) I_lm(b) at L = 30, |a| <= |b|/4 (relative error)
    translation  M2M against its transpose L2L under <A, B> = sum_lm A_lm B_lm
    multipole    a Hermite point multipole (orders 0..4) through P2M and M2M against the exact d^tuv 1/|P - r|
    gradient     the same expansion through the gradient of I_lm against the exact d/dr d^tuv 1/|P - r|
    tail         truncation error / (n!/R^(n+1) sum_{l>L} binom(l, n) x^(l-n)) for n = 0..10, must be <= 1
    t0           T0(n) with Q(n + 1/2, T0) = 1e-16
and the far, classical and near levels of site potentials and matrices against libint on a water dimer.
"""
import numpy as np
import pytest

import psi4
from psi4 import core

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


def test_site_field_selftest():
    t = core.site_field_selftest()
    assert t["addition"] < 1e-13
    assert t["translation"] < 1e-13
    assert t["multipole"] < 1e-13
    assert t["gradient"] < 1e-13
    assert t["tail"] <= 1.0
    # Q(n + 1/2, T0(n)) = 1e-16; for n = 0 this is erfc(sqrt(T0)) = 1e-16
    t0 = np.array(t["t0"])
    assert len(t0) == 11
    assert np.all(np.diff(t0) > 0)
    assert abs(t0[0] - 34.6) < 0.2
    assert abs(t0[10] - 62.3) < 0.3


def test_site_field_levels():
    """Sites from 0.5 to 60 bohr of a water dimer: every level present, potentials and matrices equal the
    per-site libint integrals (ao_potential at each site)."""
    mol = psi4.geometry("""
    units bohr
    0 1
    O  0.000  0.000  0.000
    H  0.000  1.431 -1.109
    H  0.000 -1.431 -1.109
    O  5.600  0.300  0.200
    H  6.100  1.731 -0.909
    H  6.100 -1.131 -0.909
    symmetry c1
    no_com
    no_reorient
    """)
    basis = core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    mints = core.MintsHelper(basis)
    rng = np.random.default_rng(5)
    # 12 clusters of 32 sites (radius 0.3 bohr) at 1 .. 60 bohr from the dimer centre.
    u = rng.normal(size=(12, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    centres = u * np.geomspace(1.0, 60.0, 12)[:, None] + np.array([2.8, 0.0, 0.0])
    sites = np.concatenate([c + 0.3 * rng.uniform(-1.0, 1.0, size=(32, 3)) / np.sqrt(3.0) for c in centres])
    stats = core.site_field_stats(basis, core.Matrix.from_array(sites), 0)
    assert stats["far_items"] > 0 and stats["classical_pair_sites"] > 0 and stats["near_pair_sites"] > 0
    # delta = 0: the per-order work count(n_k + delta) sums to classical_work, which counts count(n_k)
    assert np.isclose(sum(stats["classical_order_work"]) + sum(stats["centre_order_work"]), stats["classical_work"])
    nbf = basis.nbf()
    X = rng.normal(size=(nbf, nbf))
    q = rng.normal(size=(len(sites), 2))
    J = []
    for r in sites:
        ext = core.ExternalPotential()
        ext.addCharge(1.0, *r)
        J.append(np.asarray(ext.computePotentialMatrix(basis).np))
    J = np.array(J)
    phi = np.asarray(mints.electrostatic_potential_values(core.Matrix.from_array(sites), [core.Matrix.from_array(X)]).np)
    ref_phi = np.einsum("spq,pq->s", J, X)
    assert np.max(np.abs(phi[:, 0] - ref_phi)) <= 1e-12 * np.max(np.abs(ref_phi))
    V = mints.potential_operators(core.Matrix.from_array(sites), core.Matrix.from_array(q))
    for k in range(2):
        ref_V = np.einsum("s,spq->pq", q[:, k], J)
        assert np.max(np.abs(np.asarray(V[k].np) - ref_V)) <= 1e-12 * np.max(np.abs(ref_V))


def test_site_field_far_below_root():
    """(H2O)_8 grid with site clusters 12 bohr from its centre: the tree roots are never far, nodes below them are.
    Potentials, matrices (max_derivative 0), the potential of the max_derivative 1 field and the site and atom
    derivatives against the McMurchie-Davidson integrals J_s = -ao_multipole_potential(0, r_s) and field
    integrals F_s,a = ao_multipole_potential(1, r_s)[1 + a]; atoms and sites balance by translational invariance."""
    unit = np.array([[0.0, 0.0, 0.2217], [0.0, 1.4309, -0.8867], [0.0, -1.4309, -0.8867]])
    rng = np.random.default_rng(7)
    atoms = []
    for corner in np.ndindex(2, 2, 2):
        rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        atoms += list(zip("OHH", unit @ rot.T + 5.6 * np.array(corner)))
    mol = psi4.geometry("\n".join(["units bohr", "0 1"] + [f"{a} {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}"
                                                          for a, r in atoms] + ["symmetry c1", "no_com", "no_reorient"]))
    basis = core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    mints = core.MintsHelper(basis)
    mat = core.Matrix.from_array
    u = rng.normal(size=(2, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    sites = np.concatenate([2.8 + 12.0 * c + 0.3 * rng.uniform(-1.0, 1.0, size=(32, 3)) for c in u])
    nsite = len(sites)
    for d in (0, 1):
        assert core.site_field_stats(basis, mat(sites), d)["far_items"] > 0
    nbf = basis.nbf()
    X = rng.normal(size=(nbf, nbf))
    X = X + X.T
    q = rng.normal(size=nsite)
    J = -np.array([np.asarray(mints.ao_multipole_potential(0, list(r))[0].np) for r in sites])
    F = np.array([[np.asarray(M.np) for M in mints.ao_multipole_potential(1, list(r))[1:4]] for r in sites])

    ref_phi = np.einsum("spq,pq->s", J, X)
    phi = np.asarray(mints.electrostatic_potential_values(mat(sites), [mat(X)]).np)[:, 0]
    assert np.max(np.abs(phi - ref_phi)) <= 1e-12 * np.max(np.abs(ref_phi))
    ref_V = np.einsum("s,spq->pq", q, J)
    V = np.asarray(mints.potential_operators(mat(sites), mat(q[:, None]))[0].np)
    assert np.max(np.abs(V - ref_V)) <= 1e-12 * np.max(np.abs(ref_V))

    # max_derivative 1: the "SITE POTENTIAL" of a target with norm 0 is tr(X J_s)
    term = core.ResponseSites("SITES", mat(sites), mat(np.full((nsite, 1), 1.0e-3)), None).term(basis)
    phi1 = np.asarray(term.gradient(mat(X), [mat(X)], [0.0])[0]["SITE POTENTIAL"].np)[:, 0]
    assert np.max(np.abs(phi1 - ref_phi)) <= 1e-12 * np.max(np.abs(ref_phi))

    ext = core.ExternalPotential()
    for qs, r in zip(q, sites):
        ext.addCharge(float(qs), *r)
    on_atoms = np.asarray(ext.computePotentialGradients(basis, mat(X), False).np)
    on_sites = np.asarray(ext.gradient_on_charges().np)
    ref_sites = -q[:, None] * np.einsum("sapq,pq->sa", F, X)
    scale = np.max(np.abs(ref_sites))
    assert np.max(np.abs(on_sites - ref_sites)) <= 1e-11 * scale
    assert np.max(np.abs(on_atoms.sum(axis=0) + on_sites.sum(axis=0))) <= 1e-11 * scale
