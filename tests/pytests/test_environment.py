"""
Environment terms polarized by the density: psi4.core.ResponseSites, the environment= keyword and the
terms of the library solvents (PCM, ddX, PE).

A term is U[D], V[D] = dU/dD and kernel(D, X) = (dV/dD) X. For random symmetric X, Y:
    g1 = | (U[D + tX] - U[D - tX]) / 2t - tr(X V[D]) |
    g2 = max | (V[D + tX] - V[D - tX]) / 2t - kernel(D, X) |
    g3 = | tr(Y kernel(D, X)) - tr(X kernel(D, Y)) |

REKS reads the terms at the SA density D = sum_L C_L D_L: every microstate Fock carries H + V[D] and
every microstate energy the constant U[D] - tr(D V[D]).
"""
import json
import os

import numpy as np
import pytest

import psi4
from psi4 import core

from addons import using, uusing
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api]

_water = """
units bohr
0 1
O     0.000000000000     0.000000000000     0.224348285559
H    -1.423528800232     0.000000000000    -0.897393142237
H     1.423528800232     0.000000000000    -0.897393142237
symmetry c1
no_com
no_reorient
"""

# Six response sites around the water: R[s][t] = 0.5 delta_st + 0.2 cos(s - t), phi0[s] = 0.05 sin(1 + s)
_sites = np.array([[3.5, 0.4, 0.3], [-3.2, 1.0, -0.6], [0.5, 3.4, 0.2], [0.3, -3.6, 0.8], [0.9, 0.4, 4.1],
                   [-0.6, 0.7, -4.3]])
_index = np.arange(6)
_response = 0.5 * np.eye(6) + 0.2 * np.cos(_index[:, None] - _index[None, :])
_phi0 = 0.05 * np.sin(1.0 + _index)


def _random_symmetric(rng, n, scale):
    """scale (X + X^T) for an n x n matrix X of normal deviates of the generator."""
    X = rng.normal(size=(n, n))
    return scale * (X + X.T)


def _term_gates(term, D, t=1.0e-3):
    rng = np.random.default_rng(0)
    nbf = D.shape[0]
    X = _random_symmetric(rng, nbf, 0.025)
    Y = _random_symmetric(rng, nbf, 0.025)
    mat = core.Matrix.from_array

    _, V0 = term.potential(mat(D))
    V0 = V0.np.copy()
    Up, Vp = term.potential(mat(D + t * X))
    Vp = Vp.np.copy()
    Um, Vm = term.potential(mat(D - t * X))
    Vm = Vm.np.copy()
    K = [k.np.copy() for k in term.kernel(mat(D), [mat(X), mat(Y)])]
    g1 = abs((Up - Um) / (2 * t) - np.sum(X * V0))
    g2 = np.max(np.abs((Vp - Vm) / (2 * t) - K[0]))
    g3 = abs(np.sum(Y * K[0]) - np.sum(X * K[1]))
    return g1, g2, g3


def _scf_term(options, geometry):
    psi4.set_options(options)
    mol = psi4.geometry(geometry)
    _, wfn = psi4.energy("scf", return_wfn=True, molecule=mol)
    return wfn.environment()[0], (wfn.Da().np + wfn.Db().np).copy()


@pytest.mark.quick
@pytest.mark.parametrize("response", ["diagonal", "full"])
@pytest.mark.parametrize("potential", [False, True])
def test_response_sites_term(response, potential):
    """U, V and kernel of ResponseSites are consistent: dU/dD = V, kernel = dV/dD, kernel symmetric."""
    mol = psi4.geometry(_water)
    basis = core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    R = _response if response == "full" else np.diag(_response).reshape(6, 1).copy()
    phi0 = core.Vector.from_array(_phi0) if potential else None
    term = core.ResponseSites("RESPONSE SITES", core.Matrix.from_array(_sites), core.Matrix.from_array(R),
                              phi0).term(basis)
    D = _random_symmetric(np.random.default_rng(1), basis.nbf(), 0.05)
    g1, g2, g3 = _term_gates(term, D)
    assert g1 < 1.0e-10
    assert g2 < 1.0e-10
    assert g3 < 1.0e-12


# SCF energy, energy of the term, gradient and site gradient of RHF with the response sites,
# keyed by (response, with phi0).
_scf_references = {
    ("full", True): (-76.043065157900, -0.017009737327,
                     [[-0.002674053545, 0.006229899428, 0.018545567375],
                      [0.000768538937, -0.007342412462, -0.013011828873],
                      [0.004405687870, -0.002339385702, -0.013317952937]],
                     [[0.001648183729, 0.000656136828, 0.003343938070],
                      [-0.005401472958, 0.004481938333, 0.003370816117],
                      [0.000115277833, 0.000378139557, -0.000258328787],
                      [0.000331957311, -0.002358271065, -0.000602052713],
                      [0.000799997247, 0.000264914612, 0.002014469780],
                      [0.000005883576, 0.000029040471, -0.000084628031]]),
    ("full", False): (-76.031172909542, -0.004651452990,
                      [[-0.001440009927, 0.002024508569, 0.018373201130],
                       [-0.005185569447, -0.003269905559, -0.010553267328],
                       [0.007592121435, -0.000772395245, -0.010770711880]],
                      [[0.000763038135, 0.000318278176, 0.001530707475],
                       [-0.002448567753, 0.002070873035, 0.001552520921],
                       [0.000184449946, 0.000594136928, -0.000392921338],
                       [0.000171176333, -0.001175163235, -0.000310815692],
                       [0.000346866790, 0.000104438991, 0.000862020297],
                       [0.000016494489, 0.000105228340, -0.000290733585]]),
    ("diagonal", True): (-76.037357372823, -0.010984573467,
                         [[-0.002583066710, 0.003264294280, 0.018314217830],
                          [-0.002452333861, -0.005100989044, -0.011707463738],
                          [0.007254805578, -0.001078726067, -0.011215288893]],
                         [[0.000829508388, 0.000344804143, 0.001697893655],
                          [-0.003885435649, 0.003257879726, 0.002430839990],
                          [0.000124257098, 0.000414298492, -0.000276332700],
                          [0.000184783183, -0.001332103780, -0.000348632888],
                          [0.000513416269, 0.000161490365, 0.001299437101],
                          [0.000014065702, 0.000069051885, -0.000194670358]]),
    ("diagonal", False): (-76.029998269017, -0.003421713381,
                          [[-0.001824609298, 0.000748441177, 0.018158785419],
                           [-0.006055877789, -0.002629765357, -0.010220638122],
                           [0.009177268170, -0.000130661982, -0.009669961570]],
                          [[0.000300182298, 0.000128390591, 0.000610003787],
                           [-0.002110980115, 0.001791170540, 0.001333354485],
                           [0.000161601734, 0.000532746904, -0.000348261173],
                           [0.000088615041, -0.000625446400, -0.000167350297],
                           [0.000243922468, 0.000072117332, 0.000612396719],
                           [0.000019877491, 0.000113007196, -0.000308329248]]),
}


@pytest.mark.quick
@pytest.mark.parametrize("reference", ["rhf", "uhf"])
@pytest.mark.parametrize("response", ["full", "diagonal"])
@pytest.mark.parametrize("potential", [True, False])
def test_response_sites_scf_gradient(reference, response, potential):
    """RHF and UHF with response sites on closed-shell water: energy, analytic gradient and site gradient.

    The reference numbers are the analytic RHF values; the commented check below is the finite-difference one.
    """
    psi4.set_options({"basis": "cc-pvdz", "scf_type": "pk", "e_convergence": 1e-12, "d_convergence": 1e-10,
                      "reference": reference})
    mol = psi4.geometry(_water)
    element = {"sites": _sites, "response": _response if response == "full" else np.diag(_response).copy()}
    if potential:
        element["potential"] = _phi0
    environment = [element]
    ref_energy, ref_term_energy, ref_gradient, ref_site_gradient = _scf_references[(response, potential)]

    G, wfn = psi4.gradient("scf", molecule=mol, environment=environment, return_wfn=True)
    assert compare_values(ref_energy, wfn.energy(), 9, "SCF + response sites: energy")
    assert compare_values(ref_term_energy, wfn.variable("RESPONSE SITES ENERGY"), 9, "response sites energy")
    assert compare_values(np.array(ref_gradient), G.np, 8, "SCF + response sites: gradient")
    assert compare_values(np.array(ref_site_gradient), wfn.array_variable("RESPONSE SITES SITE GRADIENT").np, 8,
                          "SCF + response sites: site gradient")

    # Finite differences of the energy, 5-point stencil, step h:
    # h = 0.005
    # def five_point(f):
    #     return (f(-2) - 8.0 * f(-1) + 8.0 * f(1) - f(2)) / (12.0 * h)
    # geom0 = mol.geometry().np.copy()
    # def energy(geom, sites):
    #     lines = ["units bohr", "0 1"] + [f"{l} {r[0]:.12f} {r[1]:.12f} {r[2]:.12f}" for l, r in zip("OHH", geom)]
    #     displaced = psi4.geometry("\n".join(lines + ["symmetry c1", "no_com", "no_reorient"]))
    #     return psi4.energy("scf", molecule=displaced, environment=[dict(element, sites=sites)])
    # G_fd = np.zeros((3, 3))
    # for a in range(3):
    #     for k in range(3):
    #         def f(step):
    #             geom = geom0.copy()
    #             geom[a, k] += step * h
    #             return energy(geom, _sites)
    #         G_fd[a, k] = five_point(f)
    # Gs_fd = np.zeros((6, 3))
    # for s in range(6):
    #     for k in range(3):
    #         def f(step):
    #             sites = _sites.copy()
    #             sites[s, k] += step * h
    #             return energy(geom0, sites)
    #         Gs_fd[s, k] = five_point(f)
    # assert compare_values(G_fd, G.np, 8, "gradient against finite differences")
    # assert compare_values(Gs_fd, wfn.array_variable("RESPONSE SITES SITE GRADIENT").np, 8, "site gradient against FD")


@pytest.mark.quick
def test_environment_functions():
    """A term given by functions with a constant potential, U = tr(D V0), V = V0, gives the energy of the same
    matrix passed through external_potentials; the sites element and its term passed as functions agree."""
    psi4.set_options({"basis": "cc-pvdz", "scf_type": "pk", "e_convergence": 1e-10, "d_convergence": 1e-10})
    mol = psi4.geometry(_water)
    basis = core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    V0 = _random_symmetric(np.random.default_rng(2), basis.nbf(), 0.01)

    constant = {"name": "CONSTANT V", "potential": lambda D: (float(np.sum(D.np * V0)), core.Matrix.from_array(V0))}
    E_term = psi4.energy("scf", molecule=mol, environment=[constant])
    E_matrix = psi4.energy("scf", molecule=mol, external_potentials={"matrix": V0})
    assert compare_values(E_matrix, E_term, 9, "constant-V term against external matrix")

    element = {"sites": _sites, "response": _response}
    term = core.ResponseSites("RESPONSE SITES", core.Matrix.from_array(_sites), core.Matrix.from_array(_response),
                              None).term(basis)
    functions = {"name": "RESPONSE SITES", "potential": lambda D: term.potential(D)}
    E_sites = psi4.energy("scf", molecule=mol, environment=[element])
    E_functions = psi4.energy("scf", molecule=mol, environment=[functions])
    assert compare_values(E_sites, E_functions, 9, "sites element against its term given by functions")


@pytest.mark.quick
@uusing("pcmsolver")
@pytest.mark.parametrize("solver", ["IEFPCM", "CPCM"])
def test_pcm_term(solver):
    """dU/dD = V, kernel = dV/dD and kernel symmetry of the PCM term of a converged SCF."""
    psi4.pcm_helper(_pcm_input.replace("IEFPCM", solver))
    term, D = _scf_term({"basis": "cc-pvdz", "scf_type": "pk", "pcm": True, "pcm_scf_type": "total"}, _water)
    assert term.name == "PCM POLARIZATION"
    g1, g2, g3 = _term_gates(term, D)
    assert g1 < 1.0e-9
    assert g2 < 1.0e-9
    assert g3 < 1.0e-10


@pytest.mark.quick
@uusing("ddx")
@pytest.mark.parametrize("model", ["pcm", "cosmo", "lpb"])
def test_ddx_term(model):
    """dU/dD = V, kernel = dV/dD and kernel symmetry of the ddX term of a converged SCF."""
    options = {"basis": "cc-pvdz", "scf_type": "pk", "ddx": True, "ddx_model": model, "ddx_solvent": "water",
               "ddx_radii_set": "uff", "ddx_solvation_convergence": 1e-13}
    if model == "lpb":
        options["ddx_solvent_kappa"] = 0.11
    term, D = _scf_term(options, _water)
    assert term.name == "DD SOLVATION"
    g1, g2, g3 = _term_gates(term, D)
    assert g1 < 1.0e-9
    assert g2 < 1.0e-9
    assert g3 < 1.0e-10


@pytest.mark.quick
@uusing("cppe")
def test_pe_term():
    """dU/dD = V, kernel = dV/dD and kernel symmetry of the PE term of a converged SCF."""
    import test_cppe

    potfile = test_cppe._dump_potential("pna_6w")
    term, D = _scf_term({"basis": "sto-3g", "scf_type": "pk", "pe": True, "pe__potfile": potfile,
                         "pe__induced_convergence": 1e-13}, getattr(test_cppe, "__geoms")["pna"])
    assert term.name == "PE"
    g1, g2, g3 = _term_gates(term, D)
    assert g1 < 1.0e-9
    assert g2 < 1.0e-9
    assert g3 < 1.0e-10


_pcm_input = """
   Units = Angstrom
   Medium {
   SolverType = IEFPCM
   Solvent = Water
   }
   Cavity {
   RadiiSet = UFF
   Type = GePol
   Scaling = False
   Area = 0.3
   Mode = Implicit
   }
"""
_tight = {"scf_type": "pk", "e_convergence": 1e-11, "d_convergence": 1e-10}
_reks = {"reference": "reks", "guess": "read", "reks_use_trah": False, "reks_gvb_diis": True}


def _run(options, geometry, pcm=False, driver=psi4.energy, method="hf", **kwargs):
    core.clean()
    core.clean_options()
    psi4.set_options(options)
    if pcm:
        psi4.pcm_helper(_pcm_input)
    return driver(method, molecule=psi4.geometry(geometry), return_wfn=True, **kwargs)


@pytest.mark.quick
@pytest.mark.parametrize("backend", [
    "sites",
    pytest.param("pcm", marks=using("pcmsolver")),
    pytest.param("ddx", marks=using("ddx")),
    pytest.param("pe", marks=using("cppe")),
])
def test_reks_closed_determinant(backend, tmp_path):
    """REKS whose SA ensemble is one closed-shell determinant is RHF: with an environment term the two give
    the same energy and the same energy of the term (response sites, PCM, ddX, PE)."""
    geometry, basis, options, kwargs = _water, "cc-pvdz", {}, {}
    if backend == "sites":
        kwargs = {"environment": [{"sites": _sites, "response": _response, "potential": _phi0}]}
    elif backend == "pcm":
        options = {"pcm": True, "pcm_scf_type": "total"}
    elif backend == "ddx":
        options = {"ddx": True, "ddx_model": "pcm", "ddx_solvent": "water", "ddx_radii_set": "uff",
                   "ddx_solvation_convergence": 1e-13}
    else:
        import test_cppe

        geometry = getattr(test_cppe, "__geoms")["pna"] + "symmetry c1\nno_com\nno_reorient\n"
        basis = "sto-3g"
        options = {"pe": True, "pe__potfile": test_cppe._dump_potential("pna_6w"), "pe__induced_convergence": 1e-13}

    seed = str(tmp_path / "rhf")
    _run({"basis": basis, **_tight}, geometry)[1].to_file(seed)
    e_rhf, w_rhf = _run({"basis": basis, **_tight, **options}, geometry, pcm=backend == "pcm", **kwargs)
    one_determinant = {"reks": [2, 2], "sa_reks_configs": [], "si_reks_configs": [], "sa_reks_extra": [[1, 0, 1, 0]],
                       "sa_reks_weights": [1.0]}
    e_reks, w_reks = _run({"basis": basis, **_tight, **_reks, **one_determinant, **options}, geometry,
                          pcm=backend == "pcm", restart_file=seed + ".npy", **kwargs)
    name = w_reks.environment()[0].name
    assert name == {"sites": "RESPONSE SITES", "pcm": "PCM POLARIZATION", "ddx": "DD SOLVATION", "pe": "PE"}[backend]
    assert compare_values(e_rhf, e_reks, 9, f"REKS, one closed determinant + {name} = RHF + {name}")
    assert compare_values(w_rhf.variable(name + " ENERGY"), w_reks.variable(name + " ENERGY"), 9,
                          f"energy of the term {name}")


# Bent H4, REKS(4,4)/6-31G HF, SA over 2S = 0, 2, 4, full SI in every sector, six response sites.
_h4_x = np.array([[0.00, 0.00, 0.00], [0.10, 0.85, 1.25], [0.00, 0.05, 2.65], [0.15, 0.95, 3.95]])
_h4 = "\n".join(["0 1"] + [f"H {x:.12f} {y:.12f} {z:.12f}" for x, y, z in _h4_x] + ["symmetry c1", "no_com",
                                                                                   "no_reorient"])
_h4_sites = np.array([[3.5, 0.4, 1.0], [-3.2, 1.0, 3.0], [0.5, 5.0, 2.2], [0.3, -3.6, 5.0], [0.9, 0.4, -3.6],
                      [-0.6, 0.7, 11.5]])
_h4_options = {"basis": "6-31g", **_tight, **_reks, "reks": [4, 4],
               "sa_reks_2spin": [0, 2, 4], "sa_reks_configs": [["PPS1", "OSS1", "OSS2"], ["T_PPS1"], [0]],
               "si_reks_2spin": [0, 2, 4], "si_reks_configs": [[["full"]], [["T_PPS1"], ["full"]], [["full"]]]}
_h4_ssr = ["SSR ENERGIES K=0", "REKS SECTOR 1 SSR ENERGIES K=1", "REKS SECTOR 1 SSR ENERGIES K=2",
           "REKS SECTOR 2 SSR ENERGIES K=3"]


def _json_seed(tmp_path, test, stem):
    """The wavefunction tests/<test>/<stem>.json written as <tmp_path>/<stem>.npy; returns the path."""
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", test, stem + ".json")) as f:
        data = json.load(f)
    for group in ("matrix", "vector", "matrixarr"):
        data[group] = {k: (None if v is None else np.array(v)) for k, v in data[group].items()}
    seed = str(tmp_path / (stem + ".npy"))
    np.save(seed, data, allow_pickle=True)
    return seed


def _h4_seed(tmp_path):
    return _json_seed(tmp_path, "reks-spin-sectors", "h4_bent")


def _ssr(wfn):
    return np.concatenate([np.asarray(wfn.array_variable(k).np).ravel() for k in _h4_ssr])


@pytest.mark.quick
def test_reks_response_sites(tmp_path):
    """REKS(4,4) with response sites: SA energy, energy of the term and the lowest SI energies; the energy
    components sum to the SA energy; a constant added to U moves the SA energy and every SI energy by it."""
    seed = _h4_seed(tmp_path)
    element = {"sites": _h4_sites, "response": _response, "potential": _phi0}
    e_sa, wfn = _run(_h4_options, _h4, restart_file=seed, environment=[element])
    assert compare_values(-1.788785753927, e_sa, 9, "REKS(4,4) + response sites: E_SA")
    assert compare_values(-0.005238672514, wfn.variable("RESPONSE SITES ENERGY"), 9, "energy of the response sites")
    assert compare_values([-2.069123780206, -1.938799626357, -1.711749240260],
                          np.asarray(wfn.array_variable("SSR ENERGIES K=0").np).ravel()[:3], 8,
                          "REKS(4,4) + response sites: S0, S1, S2")
    table = sum(wfn.variable(k) for k in ("NUCLEAR REPULSION ENERGY", "ONE-ELECTRON ENERGY", "TWO-ELECTRON ENERGY",
                                          "RESPONSE SITES ENERGY"))
    assert compare_values(e_sa, table, 11, "energy components sum to E_SA")
    mints = core.MintsHelper(wfn.basisset())
    h = mints.ao_kinetic().np + mints.ao_potential().np
    assert compare_values(2.0 * np.sum(wfn.Da().np * h), wfn.variable("ONE-ELECTRON ENERGY"), 9,
                          "one-electron energy is tr(D h) without the potential of the term")

    term = core.ResponseSites("RESPONSE SITES", core.Matrix.from_array(_h4_sites), core.Matrix.from_array(_response),
                              core.Vector.from_array(_phi0)).term(wfn.basisset())

    def shifted(D):
        U, V = term.potential(D)
        return U + 0.37, V

    e_shifted, w_shifted = _run(_h4_options, _h4, restart_file=seed,
                                environment=[{"name": "RESPONSE SITES", "potential": shifted}])
    assert compare_values(e_sa + 0.37, e_shifted, 10, "U + c: E_SA moves by c")
    assert compare_values(_ssr(wfn) + 0.37, _ssr(w_shifted), 10, "U + c: every SI energy moves by c")


@pytest.mark.quick
def test_reks_constant_potential(tmp_path):
    """REKS(4,4) with a term of constant potential, U = tr(D V0), V = V0: SA and SI energies of the same
    matrix passed through external_potentials."""
    seed = _h4_seed(tmp_path)
    nbf = core.BasisSet.build(psi4.geometry(_h4), "ORBITAL", "6-31g").nbf()
    V0 = _random_symmetric(np.random.default_rng(2), nbf, 0.01)
    constant = {"name": "CONSTANT V", "potential": lambda D: (float(np.sum(D.np * V0)), core.Matrix.from_array(V0))}
    e_term, w_term = _run(_h4_options, _h4, restart_file=seed, environment=[constant])
    e_matrix, w_matrix = _run(_h4_options, _h4, restart_file=seed, external_potentials={"matrix": V0})
    assert compare_values(e_matrix, e_term, 10, "constant-V term against external matrix: E_SA")
    assert compare_values(_ssr(w_matrix), _ssr(w_term), 10, "constant-V term against external matrix: SI energies")


@pytest.mark.quick
@pytest.mark.parametrize("request_", [
    "no_gradient_sa", "no_gradient_si", "no_gradient_ref_wfn", "no_kernel_si", "no_kernel_nac", "no_kernel_property",
    "trah", pytest.param("pcm_gradient", marks=using("pcmsolver"))
])
def test_reks_environment_refusals(request_, tmp_path):
    """REKS refusals name the term: a term without gradient refuses every analytic gradient, a term without
    kernel the targets of the CP-REKS response (SI_REKS_GRAD, SI_REKS_NAC, SI_REKS_PROPERTY_FOR) and the TRAH
    solver."""
    seed = _h4_seed(tmp_path)
    term = core.ResponseSites("RESPONSE SITES", core.Matrix.from_array(_h4_sites), core.Matrix.from_array(_response),
                              core.Vector.from_array(_phi0)).term(core.BasisSet.build(psi4.geometry(_h4), "ORBITAL",
                                                                                      "6-31g"))
    no_gradient = [{"name": "NO GRADIENT", "potential": term.potential, "kernel": term.kernel}]
    no_kernel = [{"name": "NO KERNEL", "potential": term.potential, "gradient": term.gradient}]
    options = {"basis": "6-31g", "scf_type": "pk", **_reks, "reks": [4, 4]}
    kwargs = {"restart_file": seed}
    driver, pcm = psi4.gradient, False
    if request_.startswith("no_gradient"):
        name, kwargs["environment"] = "NO GRADIENT", no_gradient
    elif request_.startswith("no_kernel"):
        name, kwargs["environment"] = "NO KERNEL", no_kernel
    elif request_ == "trah":
        name, kwargs["environment"] = "NO KERNEL", no_kernel
        options.update({"reks_use_trah": True, "reks_gvb_diis": False})
        driver = psi4.energy
    else:
        name, pcm = "PCM POLARIZATION", True
        options.update({"pcm": True, "pcm_scf_type": "total"})
    if request_ in ("no_gradient_si", "no_kernel_si"):
        options["si_reks_grad"] = [[0]]
    elif request_ == "no_kernel_nac":
        options["si_reks_nac"] = [[[0, 1]]]
    elif request_ == "no_kernel_property":
        options["si_reks_property_for"] = [["S0"]]
        driver = psi4.energy
    elif request_ == "no_gradient_ref_wfn":
        kwargs = {"ref_wfn": _run(options, _h4, **kwargs)[1]}
    with pytest.raises(Exception, match=name):
        if request_ == "no_gradient_ref_wfn":
            psi4.set_options(options)
            psi4.gradient("hf", molecule=psi4.geometry(_h4), **kwargs)
        else:
            _run(options, _h4, pcm=pcm, driver=driver, **kwargs)


# Settings of the gradient and coupling references below.
_fd_settings = {"e_convergence": 1e-12, "d_convergence": 1e-12, "maxiter": 300, "dft_radial_points": 99,
                "dft_spherical_points": 590, "reks_cpreks_conv": 1e-11}
_bohr = psi4.constants.bohr2angstroms


def _molecule(symbols, x, charge_mult="0 1"):
    """Geometry string of the atoms `symbols` at the coordinates x [a0], input frame kept."""
    rows = [f"{s} {a:.12f} {b:.12f} {c:.12f}" for s, (a, b, c) in zip(symbols, x)]
    return "\n".join([charge_mult] + rows + ["units bohr", "symmetry c1", "no_com", "no_reorient"])


def _free_direction(x, Z, v):
    """v without the components that turn the frame of a DFT grid, normalized: the frame is that of the
    principal axes Q of I = sum_A Z_A y_A y_A^T (y about the centre of charge)."""
    y = x - Z @ x / Z.sum()
    _, Q = np.linalg.eigh(np.einsum("a,ai,aj->ij", Z, y, y))
    y = y @ Q
    C = np.array([[Z[A] * (Q[k, i] * y[A, j] + y[A, i] * Q[k, j]) for A in range(len(Z)) for k in range(3)]
                  for i, j in ((0, 1), (0, 2), (1, 2))])
    v = (np.eye(x.size) - C.T @ np.linalg.solve(C @ C.T, C)) @ v.ravel()
    return (v / np.linalg.norm(v)).reshape(x.shape)


# One-time FD check of a gradient reference (not run): 5-point differences of the energies read(wfn) along the
# direction v of the atoms and along the direction w of the response sites, every point from one seed.
#
# def _fd_along(read, symbols, x, v, element, w, options, method="hf", h=0.005, **kwargs):
#     def energies(x_k, sites_k):
#         return read(_run(options, _molecule(symbols, x_k), method=method,
#                          environment=[{**element, "sites": sites_k}], **kwargs)[1])
#
#     E = {k: energies(x + k * h * v, element["sites"]) for k in (-2, -1, 1, 2)}
#     on_atoms = (8.0 * (E[1] - E[-1]) - (E[2] - E[-2])) / (12.0 * h)
#     E = {k: energies(x, element["sites"] + k * h * w) for k in (-2, -1, 1, 2)}
#     return on_atoms, (8.0 * (E[1] - E[-1]) - (E[2] - E[-2])) / (12.0 * h)

# One-time FD check of a coupling reference (not run): d_IJ = [<I(x-h)|J(x+h)> - <J(x-h)|I(x+h)>] / 4h from the
# overlap of the SI states in determinants, at the steps h and h / 2, returned as their Richardson value
# (4 d(h/2) - d(h)) / 3 per coordinate. point(x) runs the energy at x; configurations(wfn) gives the
# configurations as lists of (coefficient, [(orbital, spin), ...]) and the number of orbitals they span;
# parity(phase) gives the factor of each configuration under the sign changes `phase` of the orbitals.
#
# def _overlap_fd(point, configurations, parity, x0, coordinates, h=0.005):
#     def state(x, ref=None):
#         w = point(x)
#         cf, n = configurations(w)
#         p = {"bs": w.basisset(), "C": w.Ca().to_array()[:, :n], "cf": cf,
#              "a": _array(w, "SSR COEFFICIENTS K=0").reshape(len(cf), len(cf))}
#         if ref is not None:
#             S = core.MintsHelper(ref["bs"]).ao_overlap(ref["bs"], p["bs"]).to_array()
#             phase = np.sign(np.diag(ref["C"].T @ S @ p["C"]))
#             p["C"] = p["C"] * phase
#             p["a"] = p["a"] * np.array(parity(phase))[None, :]
#             p["a"] = p["a"] * np.sign(np.sum(p["a"] * ref["a"], axis=1))[:, None]
#         return p
#
#     def determinants(M, d1, d2):
#         return np.linalg.det(np.array([[M[p, q] if s == t else 0.0 for q, t in d2] for p, s in d1]))
#
#     def coupling(atom, k, step):
#         A, B = (state(x0 + sign * step * np.eye(x0.size)[3 * atom + k].reshape(x0.shape), ref) for sign in (-1, 1))
#         M = A["C"].T @ core.MintsHelper(A["bs"]).ao_overlap(A["bs"], B["bs"]).to_array() @ B["C"]
#         G = A["a"] @ np.array([[sum(c1 * c2 * determinants(M, d1, d2) for c1, d1 in K for c2, d2 in L)
#                                 for L in B["cf"]] for K in A["cf"]]) @ B["a"].T
#         return (G - G.T) / (4.0 * step)
#
#     ref = state(x0)
#     return {(atom, k): (4.0 * coupling(atom, k, h / 2) - coupling(atom, k, h)) / 3.0 for atom, k in coordinates}

# Directions of the gradient references over the atoms of bent H4 and over six response sites.
_h4_bohr = _h4_x / _bohr
_h4_v = _free_direction(_h4_bohr, np.ones(4), np.array([[0.3, -0.1, 0.2], [-0.4, 0.5, 0.1], [0.2, 0.3, -0.6],
                                                        [-0.1, -0.7, 0.3]]))
_h4_w = np.array([[4.264912873991e-04, 1.035743780413e-01, -9.504295228484e-02],
                  [-3.087661042815e-01, -1.576332961505e-01, -3.438015376805e-01],
                  [2.085164613385e-02, 4.646494861731e-01, -1.706468469856e-01],
                  [-2.151171943022e-01, 1.698270913419e-01, 1.237318897196e-01],
                  [3.654687319419e-02, -3.225910914745e-01, -1.014153832548e-02],
                  [2.410599887676e-01, -4.660360347147e-01, -1.586543123855e-01]])


def _array(wfn, name):
    return np.asarray(wfn.array_variable(name).np)


@pytest.mark.quick
def test_reks_response_sites_gradients(tmp_path):
    """REKS(4,4), SA over three spin sectors with relax variables, response sites: the SA gradient and the
    gradients of S0, S1, T_PPS1, T1, T2, Q1 on the atoms and on the sites; couplings obey the sum rule of
    a common translation of atoms and sites."""
    seed = _h4_seed(tmp_path)
    environment = [{"sites": _h4_sites, "response": _response, "potential": _phi0}]
    orders = [[0, 1], [0], [0, 1], [0]]
    options = {**_h4_options, **_fd_settings}
    geometry = _molecule("HHHH", _h4_bohr)
    g_sa, w_sa = _run(options, geometry, driver=psi4.gradient, dertype=1, restart_file=seed, environment=environment)
    _, wfn = _run({**options, "si_reks_grad": orders, "si_reks_nac": [[[0, 1]], [], [[0, 1]], []],
                   "si_reks_analysis": ["E_TDM_VEL"]}, geometry, driver=psi4.gradient, dertype=1, restart_file=seed,
                  environment=environment)
    targets = [(K, n) for K, roots in enumerate(orders) for n in roots]
    name = "SITE GRADIENT RESPONSE SITES"
    on_atoms = [np.sum(g_sa.np * _h4_v)] + [np.sum(_array(wfn, f"SSR ROOT {n} GRADIENT CASSETTE {K}") * _h4_v)
                                             for K, n in targets]
    on_sites = [np.sum(_array(w_sa, f"SSR SA {name}") * _h4_w)] + [
        np.sum(_array(wfn, f"SSR ROOT {n} {name} CASSETTE {K}") * _h4_w) for K, n in targets]

    # References: analytic values, confirmed by the commented check below.
    ref_atoms = [0.00874009199, 0.014963104956, -0.036359858203, -0.031693595038, -0.012076123593, 0.011871561657,
                 -0.002881876767]
    ref_sites = [1.473156778373e-04, 1.051637537917e-04, -1.030771035203e-04, -2.672506461432e-05,
                 6.984218670817e-06, 4.678733664956e-05, 9.475475724213e-05]
    assert compare_values(ref_atoms, on_atoms, 1.0e-8, "g.v on the atoms: SA, S0, S1, T_PPS1, T1, T2, Q1")
    assert compare_values(ref_sites, on_sites, 1.0e-8, "g.w on the sites: SA, S0, S1, T_PPS1, T1, T2, Q1")

    # def read(w):
    #     keys = [("SSR ENERGIES K=0", [0, 1]), ("REKS SECTOR 1 SSR ENERGIES K=1", [0]),
    #             ("REKS SECTOR 1 SSR ENERGIES K=2", [0, 1]), ("REKS SECTOR 2 SSR ENERGIES K=3", [0])]
    #     return np.concatenate([[w.variable("SCF TOTAL ENERGY")]] + [_array(w, k).ravel()[r] for k, r in keys])
    #
    # fd_atoms, fd_sites = _fd_along(read, "HHHH", _h4_bohr, _h4_v, environment[0], _h4_w, options, restart_file=seed)
    # assert compare_values(fd_atoms, on_atoms, 1.0e-8, "g.v on the atoms: analytic = FD")
    # assert compare_values(fd_sites, on_sites, 1.0e-8, "g.w on the sites: analytic = FD")

    # sum_atoms d_IJ + sum_sites d_IJ = -p_IJ; the atoms alone miss it by the part on the sites.
    for K, key in ((0, "SSR VELOCITY TRANSITION DIPOLES K=0"), (2, "REKS SECTOR 1 SSR VELOCITY TRANSITION DIPOLES K=2")):
        d = _array(wfn, f"SSR NAC 0 1 CASSETTE {K}")
        d_sites = _array(wfn, f"SSR NAC 0 1 {name} CASSETTE {K}")
        p = _array(wfn, key)[0]
        assert compare_values(-p, d.sum(axis=0) + d_sites.sum(axis=0), 1.0e-9, f"NAC 0 1 of cassette {K}: sum rule")
        assert np.linalg.norm(d.sum(axis=0) + p) > 1.0e-3
    # A run without an SA target keeps the arrays of the SA density under the SA names.
    for key in ("SITE POTENTIAL", "SITE GRADIENT"):
        assert compare_values(_array(w_sa, f"SSR SA {key} RESPONSE SITES"), _array(wfn, f"SSR SA {key} RESPONSE SITES"),
                              1.0e-9, f"{key} of the SA density in the SI run")


@pytest.mark.quick
def test_reks_response_sites_nac(tmp_path):
    """He + H2 REKS(2,2) with response sites, FONs interior (REKS_FON_INTERP_DELTA 1e9): the couplings
    d01, d12, d02."""
    geometry = "0 1\nHe 0.0 0.0 0.0\nH 0.0 0.1 1.9\nH 0.3 0.0 3.6\nsymmetry c1\nno_com\nno_reorient\n"
    sites = np.array([[3.1, 0.4, 1.2], [4.2, -0.6, 2.0], [3.6, 1.5, -0.3], [-3.0, 0.8, 4.0], [0.4, -3.3, 5.5],
                      [-0.5, 3.4, 7.8]])
    environment = [{"sites": sites, "response": _response, "potential": _phi0}]
    options = {"basis": "6-31g", "scf_type": "pk", "e_convergence": 1e-11, "d_convergence": 5e-10, "maxiter": 300}
    reks = {**options, **_reks, "reks": [2, 2], "reks_fon_interp_delta": 1e9}
    _run({**options, "reference": "rohf"}, geometry, environment=environment)[1].to_file(str(tmp_path / "rohf"))
    _run(reks, geometry, restart_file=str(tmp_path / "rohf.npy"), environment=environment)[1].to_file(
        str(tmp_path / "reks"))
    _, wfn = _run({**reks, "si_reks_grad": [[0]], "si_reks_nac": [[[0, 1], [1, 2], [0, 2]]]}, geometry,
                  driver=psi4.gradient, dertype=1, restart_file=str(tmp_path / "reks.npy"), environment=environment)

    # References: analytic values with the largest element positive (the sign of a coupling follows the
    # signs of the SI vectors), confirmed by the commented check below.
    ref = {(0, 1): [[-1.497611386778e-04, 1.324204718944e-03, 2.246071486197e-02],
                    [5.730415540989e-02, -1.357208597550e-02, 2.351917693444e-01],
                    [1.163256329933e-02, -7.461951901422e-03, 1.006198972013e-01]],
           (1, 2): [[-2.263686599936e-04, -5.408549542368e-03, -1.141531979233e-01],
                    [-1.378081528844e-02, -5.941477462138e-02, 6.972300964134e-01],
                    [-6.253146252746e-02, 5.292484489535e-02, -6.722165166687e-01]],
           (0, 2): [[1.056228558723e-04, -1.389597265179e-04, -1.210055734296e-03],
                    [-1.737606135873e-02, 7.747794290866e-03, -1.028801483188e-01],
                    [4.179962187974e-02, -1.369066345946e-02, 2.385002707596e-01]]}
    for (I, J), d_ref in ref.items():
        d = _array(wfn, f"SSR NAC {I} {J} CASSETTE 0")
        d = d * np.sign(d.ravel()[np.argmax(np.abs(d))])
        assert compare_values(d_ref, d, 1.0e-8, f"d{I}{J} with response sites")

    # def configurations(w):
    #     # PPS1, OSS1, DES1 over core, a, c at the FONs of the run.
    #     ncore = (w.nalpha() + w.nbeta() - 2) // 2
    #     n_a, n_c = 2.0 * w.occupation_a().to_array()[ncore:ncore + 2]
    #     head = [(i, s) for i in range(ncore) for s in (0, 1)]
    #     a, c, t = ncore, ncore + 1, np.sqrt
    #     return [[(t(n_a / 2), head + [(a, 0), (a, 1)]), (-t(n_c / 2), head + [(c, 0), (c, 1)])],
    #             [(t(0.5), head + [(a, 0), (c, 1)]), (t(0.5), head + [(c, 0), (a, 1)])],
    #             [(t(n_c / 2), head + [(a, 0), (a, 1)]), (t(n_a / 2), head + [(c, 0), (c, 1)])]], ncore + 2
    #
    # x0 = np.array([[0.0, 0.0, 0.0], [0.0, 0.1, 1.9], [0.3, 0.0, 3.6]]) / _bohr
    # fd = _overlap_fd(lambda x: _run({**reks, "reks_report_level": 3}, _molecule(["He", "H", "H"], x),
    #                                 restart_file=str(tmp_path / "reks.npy"), environment=environment)[1],
    #                  configurations, lambda phase: [1.0, phase[-2] * phase[-1], 1.0], x0, ((1, 2), (2, 0), (2, 2), (0, 1)))
    # for (atom, k), G in fd.items():
    #     for I, J in ref:
    #         d = _array(wfn, f"SSR NAC {I} {J} CASSETTE 0")[atom, k]
    #         assert compare_values(abs(G[I, J]), abs(d), 2.0e-6, f"d{I}{J}, atom {atom}, xyz[{k}]: analytic = FD")


@pytest.mark.quick
@pytest.mark.parametrize("backend", ["sites", pytest.param("pcm", marks=using("pcmsolver"))])
def test_reks_relaxed_dipole_environment(backend, tmp_path):
    """REKS(4,4) relaxed dipoles of S0, S1, S2 (SI_REKS_PROPERTY_FOR) with response sites and with PCM."""
    seed = _h4_seed(tmp_path)
    options = {"basis": "6-31g", **_tight, **_reks, **_fd_settings, "reks": [4, 4],
               "si_reks_property_for": [["S0", "S1", "S2"]]}
    geometry = _molecule("HHHH", _h4_bohr)
    kwargs = {"environment": [{"sites": _h4_sites, "response": _response, "potential": _phi0}]}
    if backend == "pcm":
        options.update({"pcm": True, "pcm_scf_type": "total"})
        kwargs = {}
    _, wfn = _run(options, geometry, pcm=backend == "pcm", restart_file=seed, **kwargs)
    u = np.array([1.0, 2.0, -2.0]) / 3.0
    mu = [_array(wfn, f"SSR ROOT {n} RELAXED DIPOLE CASSETTE 0").ravel() @ u for n in range(3)]

    # References: analytic values, confirmed by the commented finite-field check, H' = +F.mu.
    ref = {"sites": [0.041083042882, 1.712197951065, 0.080034066839],
           "pcm": [0.025061153902, 2.182276958237, 0.148525947652]}[backend]
    assert compare_values(ref, mu, 1.0e-8, f"relaxed mu.u of S0, S1, S2, {backend}")

    # F1 = 5.0e-4
    # field = {k: v for k, v in options.items() if k != "si_reks_property_for"}
    # field.update({"perturb_h": True, "perturb_with": "DIPOLE"})
    # D = {}
    # for F in (F1, 2.0 * F1):
    #     E = [_array(_run({**field, "perturb_dipole": list(sign * F * u)}, geometry, pcm=backend == "pcm",
    #                      restart_file=seed, **kwargs)[1], "SSR ENERGIES K=0").ravel()[:3] for sign in (1.0, -1.0)]
    #     D[F] = (E[0] - E[1]) / (2.0 * F)
    # assert compare_values((4.0 * D[F1] - D[2.0 * F1]) / 3.0, mu, 2.0e-7, "relaxed mu.u = dE/dF")


@pytest.mark.quick
def test_reks_constant_potential_gradient(tmp_path):
    """A term of constant potential with a gradient function of the caller: SA and SI gradients and the
    coupling are those of the same matrix through external_potentials plus what the function returned."""
    seed = _h4_seed(tmp_path)
    nbf = core.BasisSet.build(psi4.geometry(_h4), "ORBITAL", "6-31g").nbf()
    rng = np.random.default_rng(2)
    V0 = _random_symmetric(rng, nbf, 0.01)
    M = rng.normal(size=(4, 3, nbf, nbf))
    M = 0.01 * (M + M.transpose(0, 1, 3, 2))
    c = 0.01 * rng.normal(size=(4, 3))
    returned = []

    def gradient(D, P, s):
        out = []
        for P_t, s_t in zip(P, s):
            returned.append(np.einsum("akpq,pq->ak", M, P_t.np) + s_t * c)
            out.append({"GRADIENT": core.Matrix.from_array(returned[-1])})
        return out

    term = {"name": "CONSTANT V", "potential": lambda D: (float(np.sum(D.np * V0)), core.Matrix.from_array(V0)),
            "kernel": lambda D, X: [core.Matrix(nbf, nbf) for _ in X], "gradient": gradient}
    options = {"basis": "6-31g", **_tight, **_reks, "reks": [4, 4]}
    g_matrix, _ = _run(options, _h4, driver=psi4.gradient, dertype=1, restart_file=seed,
                       external_potentials={"matrix": V0})
    g_term, _ = _run(options, _h4, driver=psi4.gradient, dertype=1, restart_file=seed, environment=[term])
    assert compare_values(g_matrix.np + returned[0], g_term.np, 1.0e-9, "SA gradient")

    si = {**options, "si_reks_grad": [[0, 1]], "si_reks_nac": [[[0, 1]]]}
    _, w_matrix = _run(si, _h4, driver=psi4.gradient, dertype=1, restart_file=seed, external_potentials={"matrix": V0})
    returned.clear()
    _, w_term = _run(si, _h4, driver=psi4.gradient, dertype=1, restart_file=seed, environment=[term])
    # Targets of the batch: S0, S1, the residual of the pair, its model (scaled by 1 / (E_1 - E_0)) and the SA
    # density, which closes the batch of a run without an SA target.
    assert len(returned) == 5
    for n in (0, 1):
        key = f"SSR ROOT {n} GRADIENT CASSETTE 0"
        assert compare_values(_array(w_matrix, key) + returned[n], _array(w_term, key), 1.0e-9, f"S{n} gradient")
    E = _array(w_term, "SSR ENERGIES K=0").ravel()
    d_matrix, d_term = _array(w_matrix, "SSR NAC 0 1 CASSETTE 0"), _array(w_term, "SSR NAC 0 1 CASSETTE 0")
    sign = np.sign(np.sum(d_matrix * d_term))
    assert compare_values(sign * d_matrix + returned[2] + returned[3] / (E[1] - E[0]), d_term, 1.0e-8,
                          "coupling d01")


@pytest.mark.quick
def test_reks_response_sites_hybrid_df(tmp_path):
    """REKS(2,2) B3LYP with density fitting and response sites: the SA gradient and the gradients of S0, S1,
    S2 on the atoms and on the sites."""
    seed = _h4_seed(tmp_path)
    environment = [{"sites": _h4_sites, "response": _response, "potential": _phi0}]
    options = {"basis": "6-31g", "scf_type": "df", **_reks, **_fd_settings, "reks": [2, 2]}
    geometry = _molecule("HHHH", _h4_bohr)
    g_sa, w_sa = _run(options, geometry, driver=psi4.gradient, method="b3lyp", dertype=1, restart_file=seed,
                      environment=environment)
    _, wfn = _run({**options, "si_reks_grad": [[0, 1, 2]]}, geometry, driver=psi4.gradient, method="b3lyp", dertype=1,
                  restart_file=seed, environment=environment)
    name = "SITE GRADIENT RESPONSE SITES"
    on_atoms = [np.sum(g_sa.np * _h4_v)] + [np.sum(_array(wfn, f"SSR ROOT {n} GRADIENT CASSETTE 0") * _h4_v)
                                             for n in range(3)]
    on_sites = [np.sum(_array(w_sa, f"SSR SA {name}") * _h4_w)] + [
        np.sum(_array(wfn, f"SSR ROOT {n} {name} CASSETTE 0") * _h4_w) for n in range(3)]

    # References: analytic values, confirmed by the commented check below.
    assert compare_values([0.009855410552, 0.027302127008, -0.004094361337, -0.076943803073], on_atoms, 1.0e-8,
                          "g.v on the atoms: SA, S0, S1, S2")
    assert compare_values([0.000155030998, 0.000178527513, 0.000137878987, -0.000131261162], on_sites, 1.0e-8,
                          "g.w on the sites: SA, S0, S1, S2")

    # def read(w):
    #     return np.concatenate([[w.variable("SCF TOTAL ENERGY")], _array(w, "SSR ENERGIES K=0").ravel()[:3]])
    #
    # fd_atoms, fd_sites = _fd_along(read, "HHHH", _h4_bohr, _h4_v, environment[0], _h4_w, options, method="b3lyp",
    #                                restart_file=seed)
    # assert compare_values(fd_atoms, on_atoms, 1.0e-8, "g.v on the atoms: analytic = FD")
    # assert compare_values(fd_sites, on_sites, 1.0e-8, "g.w on the sites: analytic = FD")


@pytest.mark.quick
def test_reks_response_sites_hybrid_44(tmp_path):
    """REKS(4,4) BHHLYP with density fitting and response sites, stretched C2H4 bent out of its plane, SA with
    the all-alpha determinant: the SA gradient and the gradients of S0 and S4 of the second SI cassette."""
    planar = _json_seed(tmp_path, "reks-c2h4-grad-sa", "c2h4_reks44_grad_dfsg1_R2.320")

    zc, dx1, dz1, dx2, dz2 = 1.160, 0.92892, 0.56258, 0.93747, 0.56776
    x = np.array([[0.02, 0.01, zc], [0.0, 0.0, -zc], [dx1, 0.10, zc + dz1 + 0.03], [-dx1, 0.0, zc + dz1],
                  [dx2 + 0.04, -0.06, -zc - dz2], [-dx2, 0.0, -zc - dz2]]) / _bohr
    v = _free_direction(x, np.array([6.0, 6.0, 1.0, 1.0, 1.0, 1.0]),
                        np.array([[0.3, -0.1, 0.2], [-0.4, 0.5, 0.1], [0.2, 0.3, -0.6], [-0.1, -0.7, 0.3],
                                  [0.25, 0.15, -0.35], [-0.2, 0.4, 0.1]]))
    sites = np.array([[4.5, 0.5, 1.0], [-4.2, 1.0, -0.6], [0.5, 4.0, 0.2], [0.3, -3.8, 0.8], [0.9, 0.4, 6.5],
                      [-0.6, 0.7, -6.8]])
    environment = [{"sites": sites, "response": _response, "potential": _phi0}]
    options = {"basis": "6-31G(d)", "scf_type": "df", "df_scf_guess": False, **_reks, **_fd_settings,
               "reks_diis_formulation": "ORBITAL", "diis": False, "scf_initial_accelerator": "NONE", "level_shift": 0.6,
               "level_shift_adapt": True, "reks": [4, 4], "sa_reks_configs": ["PPS1", "OSS1", "OSS2"],
               "sa_reks_extra": [[1, 1, 1, 1, 0, 0, 0, 0]], "si_reks_configs": [[0, 2, 3, 16, 17], list(range(18))]}
    geometry = _molecule("CCHHHH", x)
    seed = str(tmp_path / "bent")
    _run(options, geometry, method="bhhlyp", restart_file=planar,
         environment=environment)[1].to_file(seed)
    seed += ".npy"
    g_sa, w_sa = _run(options, geometry, driver=psi4.gradient, method="bhhlyp", dertype=1, restart_file=seed,
                      environment=environment)
    _, wfn = _run({**options, "si_reks_grad": [[], [0, 4]]}, geometry, driver=psi4.gradient, method="bhhlyp",
                  dertype=1, restart_file=seed, environment=environment)
    name = "SITE GRADIENT RESPONSE SITES"
    on_atoms = [np.sum(g_sa.np * v)] + [np.sum(_array(wfn, f"SSR ROOT {n} GRADIENT CASSETTE 1") * v) for n in (0, 4)]
    on_sites = [np.sum(_array(w_sa, f"SSR SA {name}") * _h4_w)] + [
        np.sum(_array(wfn, f"SSR ROOT {n} {name} CASSETTE 1") * _h4_w) for n in (0, 4)]

    # References: analytic values, confirmed by the commented check below.
    assert compare_values([0.015255782472, 0.031413410428, 0.003300377886], on_atoms, 1.0e-8,
                          "g.v on the atoms: SA, S0, S4")
    assert compare_values([-0.000194840296, -0.000303392171, -0.000152254655], on_sites, 1.0e-8,
                          "g.w on the sites: SA, S0, S4")

    # def read(w):
    #     return np.concatenate([[w.variable("SCF TOTAL ENERGY")], _array(w, "SSR ENERGIES K=1").ravel()[[0, 4]]])
    #
    # fd_atoms, fd_sites = _fd_along(read, "CCHHHH", x, v, environment[0], _h4_w, options, method="bhhlyp",
    #                                restart_file=seed)
    # assert compare_values(fd_atoms, on_atoms, 2.0e-8, "g.v on the atoms: analytic = FD")
    # assert compare_values(fd_sites, on_sites, 2.0e-8, "g.w on the sites: analytic = FD")


@pytest.mark.quick
@pytest.mark.parametrize("fon", ["pinned", "below_bound"])
def test_reks_response_sites_fon_bound(fon, tmp_path):
    """REKS(2,2) with response sites and the SA FON variable on both sides of its classification: on its upper
    bound (water, no response row) and free a few 1e-5 below it (He + H2); gradients of S0, S1, S2."""
    if fon == "pinned":
        symbols, Z, basis = "OHH", np.array([8.0, 1.0, 1.0]), "cc-pvdz"
        x = np.array([[0.0, 0.0, 0.224348285559], [-1.423528800232, 0.0, -0.897393142237],
                      [1.423528800232, 0.05, -0.897393142237]])
        sites = _sites
        ref_fon, ref_atoms = 1.99999999, [0.009550761189, -0.091888353748, -0.277624134154]
        ref_sites = [-0.001060811381, 0.001622668962, 0.004016165912]
    else:
        # He + H2 with the H-H distance 0.8 A.
        symbols, Z, basis = ["He", "H", "H"], np.array([2.0, 1.0, 1.0]), "6-31g"
        x = np.array([[0.0, 0.0, 0.0], [0.0, 0.1, 1.9], [0.3, 0.0, 3.6]]) / _bohr
        bond = x[2] - x[1]
        x[2] = x[1] + bond / np.linalg.norm(bond) * 0.8 / _bohr
        sites = np.array([[3.1, 0.4, 1.2], [4.2, -0.6, 2.0], [3.6, 1.5, -0.3], [-3.0, 0.8, 4.0], [0.4, -3.3, 5.5],
                          [-0.5, 3.4, 7.8]])
        ref_fon, ref_atoms = 1.9999572167, [-0.020000498163, 0.083266213069, 0.380273850472]
        ref_sites = [-7.295554922470e-05, -2.669059057817e-04, -4.281325349659e-04]
    v = _free_direction(x, Z, np.array([[0.3, -0.1, 0.2], [-0.4, 0.5, 0.1], [0.2, 0.3, -0.6]]))
    environment = [{"sites": sites, "response": _response, "potential": _phi0}]
    options = {"basis": basis, "scf_type": "pk", **_reks, **_fd_settings, "reks": [2, 2]}
    geometry = _molecule(symbols, x)
    _run({"basis": basis, "scf_type": "pk", "reference": "rohf", "e_convergence": 1e-10, "d_convergence": 1e-8},
         geometry, environment=environment)[1].to_file(str(tmp_path / "rohf"))
    w_seed = _run(options, geometry, restart_file=str(tmp_path / "rohf.npy"), environment=environment)[1]
    w_seed.to_file(str(tmp_path / "reks"))
    seed = str(tmp_path / "reks.npy")
    _, wfn = _run({**options, "si_reks_grad": [[0, 1, 2]]}, geometry, driver=psi4.gradient, dertype=1,
                  restart_file=seed, environment=environment)
    on_atoms = [np.sum(_array(wfn, f"SSR ROOT {n} GRADIENT CASSETTE 0") * v) for n in range(3)]
    on_sites = [np.sum(_array(wfn, f"SSR ROOT {n} SITE GRADIENT RESPONSE SITES CASSETTE 0") * _h4_w) for n in range(3)]

    # References: analytic values, confirmed by the commented check below.
    assert compare_values(ref_fon, _array(w_seed, "REKS FON").ravel()[0], 1.0e-8, "SA FON")
    assert compare_values(ref_atoms, on_atoms, 1.0e-8, "g.v on the atoms: S0, S1, S2")
    assert compare_values(ref_sites, on_sites, 1.0e-8, "g.w on the sites: S0, S1, S2")

    # fd_atoms, fd_sites = _fd_along(lambda w: _array(w, "SSR ENERGIES K=0").ravel()[:3], symbols, x, v, environment[0],
    #                                _h4_w, options, restart_file=seed)
    # assert compare_values(fd_atoms, on_atoms, 1.0e-8, "g.v on the atoms: analytic = FD")
    # assert compare_values(fd_sites, on_sites, 1.0e-8, "g.w on the sites: analytic = FD")


@pytest.mark.quick
def test_reks_response_sites_nac_44(tmp_path):
    """Bent H4 REKS(4,4) with response sites, SI over PPS1, OSS1, OSS2, FONs interior
    (REKS_FON_INTERP_DELTA 1e9): the couplings d01, d12, d02."""
    seed = _h4_seed(tmp_path)
    environment = [{"sites": _h4_sites, "response": _response, "potential": _phi0}]
    options = {"basis": "6-31g", "scf_type": "pk", **_reks, **_fd_settings, "d_convergence": 1e-10, "reks": [4, 4],
               "reks_fon_interp_delta": 1e9, "si_reks_configs": [["PPS1", "OSS1", "OSS2"]]}
    geometry = _molecule("HHHH", _h4_bohr)
    _run(options, geometry, restart_file=seed, environment=environment)[1].to_file(str(tmp_path / "reks"))
    seed = str(tmp_path / "reks.npy")
    _, wfn = _run({**options, "si_reks_grad": [[0]], "si_reks_nac": [[[0, 1], [1, 2], [0, 2]]]}, geometry,
                  driver=psi4.gradient, dertype=1, restart_file=seed, environment=environment)

    # References: analytic values with the largest element positive, confirmed by the commented check below.
    ref = {(0, 1): [[0.007456704159, 0.061120873891, 0.142365881548],
                    [0.004728979843, 0.041258948828, 0.123280671973],
                    [0.005605133008, 0.034544966465, 0.088776276667],
                    [0.010950785054, 0.056871340382, 0.132262061535]],
           (1, 2): [[1.959138025944e-04, 1.649606648398e-03, 4.555175445587e-02],
                    [2.847189837944e-03, 2.290951414436e-02, 5.145755910509e-03],
                    [-3.729490076828e-03, -2.492750412692e-02, -1.183323092259e-02],
                    [1.868720739562e-05, 1.609655971897e-03, -4.088851273164e-02]],
           (0, 2): [[0.007846977557, 0.067186110928, 0.046369751288],
                    [0.015937826709, 0.107366857352, -0.023008692386],
                    [0.012904969865, 0.116057419421, -0.016854923814],
                    [0.010438514262, 0.064778420671, 0.043764208566]]}
    for (I, J), d_ref in ref.items():
        d = _array(wfn, f"SSR NAC {I} {J} CASSETTE 0")
        d = d * np.sign(d.ravel()[np.argmax(np.abs(d))])
        assert compare_values(d_ref, d, 1.0e-8, f"d{I}{J} with response sites")

    # def configurations(w):
    #     # PPS1 = A[Phi_0(a,d) Phi_0(b,c)] at the FONs n, OSS1 = A[Phi_1(a,d) Phi_0(b,c)] and
    #     # OSS2 = A[Phi_0(a,d) Phi_1(b,c)] at the FONs m; Phi_0(x,y) = sqrt(n_x/2) x xbar - sqrt(n_y/2) y ybar,
    #     # Phi_1(x,y) = (x ybar + y xbar) / sqrt(2).
    #     ncore = (w.nalpha() + w.nbeta() - 4) // 2
    #     n, m = _array(w, "REKS FON").ravel(), _array(w, "REKS M_FON").ravel()
    #     head = [(i, s) for i in range(ncore) for s in (0, 1)]
    #     a, b, c, d = (ncore + i for i in range(4))
    #     closed = lambda x, y, n_x: [(np.sqrt(n_x / 2), [(x, 0), (x, 1)]), (-np.sqrt((2.0 - n_x) / 2), [(y, 0), (y, 1)])]
    #     open_ = lambda x, y: [(np.sqrt(0.5), [(x, 0), (y, 1)]), (np.sqrt(0.5), [(y, 0), (x, 1)])]
    #     product = lambda g1, g2: [(c1 * c2, head + d1 + d2) for c1, d1 in g1 for c2, d2 in g2]
    #     return [product(closed(a, d, n[0]), closed(b, c, n[1])), product(open_(a, d), closed(b, c, m[1])),
    #             product(closed(a, d, m[0]), open_(b, c))], ncore + 4
    #
    # fd = _overlap_fd(lambda x: _run({**options, "reks_report_level": 3}, _molecule("HHHH", x), restart_file=seed,
    #                                 environment=environment)[1],
    #                  configurations, lambda phase: [1.0, phase[-4] * phase[-1], phase[-3] * phase[-2]], _h4_bohr,
    #                  ((1, 2), (2, 0), (3, 1), (0, 1)))
    # for (atom, k), G in fd.items():
    #     for I, J in ref:
    #         d = _array(wfn, f"SSR NAC {I} {J} CASSETTE 0")[atom, k]
    #         assert compare_values(abs(G[I, J]), abs(d), 1.0e-7, f"d{I}{J}, atom {atom}, xyz[{k}]: analytic = FD")


@pytest.mark.quick
def test_reks_environment_functions_response(tmp_path):
    """A term with a kernel given by Python functions that return new matrices on every call (the response
    sites behind functions): the gradients, the couplings and every site array are those of the sites
    element."""
    seed = _h4_seed(tmp_path)
    element = {"sites": _h4_sites, "response": _response, "potential": _phi0}
    term = core.ResponseSites("RESPONSE SITES", core.Matrix.from_array(_h4_sites), core.Matrix.from_array(_response),
                              core.Vector.from_array(_phi0)).term(core.BasisSet.build(psi4.geometry(_h4), "ORBITAL",
                                                                                      "6-31g"))

    def potential(D):
        U, V = term.potential(D)
        return U, V.clone()

    functions = {"name": "RESPONSE SITES", "potential": potential,
                 "kernel": lambda D, X: [M.clone() for M in term.kernel(D, X)],
                 "gradient": lambda D, P, s: [{key: value.clone() for key, value in arrays.items()}
                                              for arrays in term.gradient(D, P, s)]}
    options = {"basis": "6-31g", **_tight, **_reks, "reks": [4, 4], "si_reks_grad": [[0, 1]],
               "si_reks_nac": [[[0, 1]]]}
    _, w_sites = _run(options, _h4, driver=psi4.gradient, dertype=1, restart_file=seed, environment=[element])
    _, w_functions = _run(options, _h4, driver=psi4.gradient, dertype=1, restart_file=seed, environment=[functions])
    names = [f"SSR ROOT {n} {what} CASSETTE 0" for n in (0, 1)
             for what in ("GRADIENT", "SITE GRADIENT RESPONSE SITES", "SITE POTENTIAL RESPONSE SITES")]
    names += ["SSR SA SITE GRADIENT RESPONSE SITES", "SSR SA SITE POTENTIAL RESPONSE SITES"]
    for key in names:
        assert compare_values(_array(w_sites, key), _array(w_functions, key), 1.0e-10, key)
    # A coupling and its site arrays carry the sign of the SI vectors of the run.
    sign = np.sign(np.sum(_array(w_sites, "SSR NAC 0 1 CASSETTE 0") * _array(w_functions, "SSR NAC 0 1 CASSETTE 0")))
    for what in ("", " SITE GRADIENT RESPONSE SITES", " SITE POTENTIAL RESPONSE SITES"):
        key = f"SSR NAC 0 1{what} CASSETTE 0"
        assert compare_values(_array(w_sites, key), sign * _array(w_functions, key), 1.0e-10, key)
    assert np.max(np.abs(_array(w_sites, "SSR NAC 0 1 SITE POTENTIAL RESPONSE SITES CASSETTE 0"))) > 1.0e-4


# He + H2, REKS(2,2)/6-31G: response sites, a point charge with two diffuse charges, three point charges.
_heh2_x = np.array([[0.0, 0.0, 0.0], [0.0, 0.1, 1.9], [0.3, 0.0, 3.6]]) / _bohr
_heh2 = _molecule(["He", "H", "H"], _heh2_x)
_heh2_sites = np.array([[-3.0, 0.8, 4.0], [0.4, -3.3, 5.5], [-0.5, 3.4, 7.8], [-3.5, -1.0, 0.5], [1.0, 3.9, 3.9],
                        [2.0, -3.0, 1.0]])
_heh2_sites_trah = np.array([[3.1, 0.4, 1.2], [4.2, -0.6, 2.0], [3.6, 1.5, -0.3], [-3.0, 0.8, 4.0], [0.4, -3.3, 5.5],
                             [-0.5, 3.4, 7.8]])
_heh2_fixed = {"points": [[-0.8, [3.1, 0.4, 1.2]]],
               "diffuse": [[0.4, [4.2, -0.6, 2.0], 0.8], [0.4, [3.6, 1.5, -0.3], 1.5]]}
_heh2_points = np.array([[-0.8, 3.1, 0.4, 1.2], [0.4, 4.2, -0.6, 2.0], [0.3, -2.9, 1.5, 5.3]])
_heh2_options = {"basis": "6-31g", "scf_type": "pk", "e_convergence": 1e-12, "d_convergence": 1e-11, "maxiter": 300}
_heh2_reks = {**_heh2_options, **_reks, "reks": [2, 2], "reks_cpreks_conv": 1e-11}


def _heh2_seed(tmp_path, options, **kwargs):
    """The REKS solution of He + H2 with its surroundings, reached from ROHF orbitals."""
    _run({**_heh2_options, "reference": "rohf"}, _heh2, **kwargs)[1].to_file(str(tmp_path / "rohf"))
    _run(options, _heh2, restart_file=str(tmp_path / "rohf.npy"), **kwargs)[1].to_file(str(tmp_path / "reks"))
    return str(tmp_path / "reks.npy")


@pytest.mark.quick
@pytest.mark.parametrize("case", [
    "heh2_hf_sites", "heh2_b3lyp_sites", pytest.param("heh2_b3lyp_pcm", marks=using("pcmsolver")), "h4_hf_sites"
])
def test_reks_trah_environment(case, tmp_path):
    """The TRAH solver with an environment term reaches the SA energy of GVB-DIIS from the same seed: pure
    TRAH on He + H2 REKS(2,2) (ROHF seed), TRAH steps followed by GVB-DIIS on bent H4 REKS(4,4). Each pair
    gives one energy without the term."""
    system, method, backend = case.split("_")
    options = {"scf_type": "pk", "e_convergence": 1e-12, "d_convergence": 1e-10, "maxiter": 300, "basis": "6-31g",
               "reference": "reks", "guess": "read"}
    kwargs, pcm = {}, backend == "pcm"
    if system == "heh2":
        geometry, sites, trah = _heh2, _heh2_sites_trah, {"reks_use_trah": True, "reks_gvb_diis": False}
        options["reks"] = [2, 2]
        _run({"basis": "6-31g", "scf_type": "pk", "reference": "rohf", "e_convergence": 1e-10, "d_convergence": 1e-8},
             geometry)[1].to_file(str(tmp_path / "rohf"))
        kwargs["restart_file"] = str(tmp_path / "rohf.npy")
    else:
        geometry, sites, trah = _h4, _h4_sites, {"reks_use_trah": True, "reks_gvb_diis": True}
        options["reks"] = [4, 4]
        kwargs["restart_file"] = _h4_seed(tmp_path)
    gvb = {"reks_use_trah": False, "reks_gvb_diis": True}
    # Without the term: one energy from the two solvers.
    e_gvb, _ = _run({**options, **gvb}, geometry, method=method, **kwargs)
    e_trah, _ = _run({**options, **trah}, geometry, method=method, **kwargs)
    ref_bare = {"heh2_hf": -3.680897496999, "heh2_b3lyp": -3.829771268446, "h4_hf": -1.765757375038}[
        f"{system}_{method}"]
    assert compare_values(ref_bare, e_gvb, 9, f"{case}: E_SA without the term, GVB-DIIS")
    assert compare_values(e_gvb, e_trah, 9, f"{case}: E_SA without the term, TRAH = GVB-DIIS")

    if pcm:
        options.update({"pcm": True, "pcm_scf_type": "total"})
    else:
        kwargs["environment"] = [{"sites": sites, "response": _response, "potential": _phi0}]
    e_gvb, _ = _run({**options, **gvb}, geometry, pcm=pcm, method=method, **kwargs)
    e_trah, _ = _run({**options, **trah}, geometry, pcm=pcm, method=method, **kwargs)
    ref = {"heh2_hf_sites": -3.688719783905, "heh2_b3lyp_sites": -3.834484643172, "heh2_b3lyp_pcm": -3.829808475932,
           "h4_hf_sites": -1.770554256310}[case]
    assert compare_values(ref, e_gvb, 9, f"{case}: E_SA, GVB-DIIS")
    assert compare_values(e_gvb, e_trah, 9, f"{case}: E_SA, TRAH = GVB-DIIS")


def _site_potential(wfn, x, coords, P):
    """Potential of the nuclei at x and of the density P at the points coords: the stock call."""
    electronic = core.MintsHelper(wfn.basisset()).electrostatic_potential_value(
        core.Vector.from_array(np.ones(len(coords))), core.Matrix.from_array(coords), core.Matrix.from_array(P)).np
    Z = np.array([wfn.molecule().Z(A) for A in range(wfn.molecule().natom())])
    return np.array([np.sum(Z / np.linalg.norm(x - r, axis=1)) for r in coords]) + np.asarray(electronic)


@pytest.mark.quick
def test_reks_state_potential_on_sites(tmp_path):
    """The potential of an SI state at points outside the molecule from its relaxed density by the stock call:
    phi_s[P_I] = sum_A Z_A / |r_s - R_A| + electrostatic_potential_value(1, r_s, P_I),
    P_I = SSR ROOT I RELAXED DENSITY CASSETTE 0. At a point charge q_s it is dE_I/dq_s; on the response sites it
    is the site potential of the state that the gradient publishes, less phi0. He + H2 REKS(2,2) with three
    point charges and six response sites."""
    charges = [[q, list(r)] for q, r in zip(_heh2_points[:, 0], _heh2_points[:, 1:])]
    kwargs = {"external_potentials": charges,
              "environment": [{"sites": _heh2_sites, "response": _response, "potential": _phi0}]}
    seed = _heh2_seed(tmp_path, _heh2_reks, **kwargs)
    _, wfn = _run({**_heh2_reks, "si_reks_grad": [[0, 1, 2]], "si_reks_property_for": [["S0", "S1", "S2"]]}, _heh2,
                  driver=psi4.gradient, dertype=1, restart_file=seed, **kwargs)
    P = [_array(wfn, f"SSR ROOT {n} RELAXED DENSITY CASSETTE 0") for n in range(3)]
    phi = np.array([_site_potential(wfn, _heh2_x, _heh2_points[:, 1:], P_n) for P_n in P])

    # References: analytic values, confirmed by the commented check below (dE_I/dq_s by 5-point differences).
    ref = [[0.008416296834, 0.002837222789, -0.004959258642],
           [0.080261066707, 0.048817970069, 0.035744328547],
           [-0.087033439023, -0.048326104476, -0.016131924806]]
    assert compare_values(ref, phi, 1.0e-8, "phi_s[P_I] of S0, S1, S2 at the point charges")
    for n in range(3):
        assert compare_values(_phi0 + _site_potential(wfn, _heh2_x, _heh2_sites, P[n]),
                              _array(wfn, f"SSR ROOT {n} SITE POTENTIAL RESPONSE SITES CASSETTE 0").ravel(), 1.0e-10,
                              f"site potential of S{n} = phi0 + potential of its relaxed density")

    # def energies(s, dq):
    #     moved = _heh2_points.copy()
    #     moved[s, 0] += dq
    #     moved = [[q, list(r)] for q, r in zip(moved[:, 0], moved[:, 1:])]
    #     return _array(_run(_heh2_reks, _heh2, restart_file=seed, external_potentials=moved,
    #                        environment=kwargs["environment"])[1], "SSR ENERGIES K=0").ravel()[:3]
    #
    # h = 0.01
    # fd = np.array([(8.0 * (energies(s, h) - energies(s, -h)) - (energies(s, 2 * h) - energies(s, -2 * h))) / (12.0 * h)
    #                for s in range(3)]).T
    # assert compare_values(fd, phi, 1.0e-8, "dE_I/dq_s = phi_s[P_I]")


@pytest.mark.quick
def test_reks_couplings_on_sites(tmp_path):
    """He + H2 REKS(2,2) with a point charge, two diffuse charges and six response sites: the coupling vector
    d01 on every site (FONs interior, REKS_FON_INTERP_DELTA 1e9) and the SA forces on the fixed charges."""
    kwargs = {"external_potentials": _heh2_fixed,
              "environment": [{"sites": _heh2_sites, "response": _response, "potential": _phi0}]}
    reks = {**_heh2_reks, "reks_fon_interp_delta": 1e9}
    seed = _heh2_seed(tmp_path, reks, **kwargs)
    _, wfn = _run({**reks, "si_reks_grad": [[0]], "si_reks_nac": [[[0, 1]]]}, _heh2, driver=psi4.gradient, dertype=1,
                  restart_file=seed, **kwargs)

    # References: analytic values in the sign that makes the largest element of d01 on the atoms positive (a
    # coupling follows the signs of the SI vectors), confirmed by the commented check below.
    d01 = _array(wfn, "SSR NAC 0 1 CASSETTE 0")
    sign = np.sign(d01.ravel()[np.argmax(np.abs(d01))])
    ref = {"CHARGE GRADIENT": [[-0.038582429178, -0.001491633122, 0.013076611690]],
           "DIFFUSE GRADIENT 0": [[0.012670066916, -0.002585952562, 0.003166217933],
                                  [0.007781033974, 0.002406136873, -0.004082656998]],
           "SITE GRADIENT RESPONSE SITES": [[0.006793024639, -0.001286500908, -0.005124808366],
                                            [-0.000126965056, -0.000662786922, -0.000767902348],
                                            [0.001088945288, -0.002798559762, 0.000540316999],
                                            [-0.000529440543, -0.000208042853, -0.000299837596],
                                            [0.000179807171, 0.000277646903, 0.000530290413],
                                            [-0.000863174562, 0.001247141009, 0.000362899184]]}
    for name, d_ref in ref.items():
        assert compare_values(d_ref, sign * _array(wfn, f"SSR NAC 0 1 {name} CASSETTE 0"), 1.0e-8, f"d01, {name}")

    # A site coordinate displaced by -h and +h, every point from the seed: d01 on the site is
    # [<S0(-h)|S1(+h)> - <S1(-h)|S0(+h)>] / 4h from the overlap of the SI states in determinants.
    #
    # def configurations(w):
    #     # PPS1, OSS1, DES1 over core, a, c at the FONs of the run.
    #     ncore = (w.nalpha() + w.nbeta() - 2) // 2
    #     n_a, n_c = 2.0 * w.occupation_a().to_array()[ncore:ncore + 2]
    #     head = [(i, s) for i in range(ncore) for s in (0, 1)]
    #     a, c, t = ncore, ncore + 1, np.sqrt
    #     return [[(t(n_a / 2), head + [(a, 0), (a, 1)]), (-t(n_c / 2), head + [(c, 0), (c, 1)])],
    #             [(t(0.5), head + [(a, 0), (c, 1)]), (t(0.5), head + [(c, 0), (a, 1)])],
    #             [(t(n_c / 2), head + [(a, 0), (a, 1)]), (t(n_a / 2), head + [(c, 0), (c, 1)])]], ncore + 2
    #
    # def point(sites):
    #     # x of _overlap_fd holds the response sites; the atoms and the fixed charges stay.
    #     return _run({**reks, "reks_report_level": 3}, _heh2, restart_file=seed,
    #                 external_potentials=_heh2_fixed, environment=[{**kwargs["environment"][0], "sites": sites}])[1]
    #
    # fd = _overlap_fd(point, configurations, lambda phase: [1.0, phase[-2] * phase[-1], 1.0], _heh2_sites,
    #                  ((0, 0), (1, 1), (3, 2), (4, 0), (5, 1)))
    # for (site, k), G in fd.items():
    #     d = _array(wfn, "SSR NAC 0 1 SITE GRADIENT RESPONSE SITES CASSETTE 0")[site, k]
    #     assert compare_values(abs(G[0, 1]), abs(d), 1.0e-7, f"d01, response site {site}, xyz[{k}]: analytic = FD")

    _, w_sa = _run(_heh2_reks, _heh2, driver=psi4.gradient, dertype=1,
                   restart_file=_heh2_seed(tmp_path, _heh2_reks, **kwargs), **kwargs)
    # References: analytic values, confirmed by 5-point differences of E_SA in every coordinate of the charges.
    assert compare_values([[0.015691624242, 0.000780933646, -0.005719592701]], _array(w_sa, "SSR SA CHARGE GRADIENT"),
                          1.0e-8, "SA force on the point charge")
    assert compare_values([[-0.005387095314, 0.001069636752, -0.000888563064],
                           [-0.003129525503, -0.001008418639, 0.001737306774]],
                          _array(w_sa, "SSR SA DIFFUSE GRADIENT 0"), 1.0e-8, "SA forces on the diffuse charges")
