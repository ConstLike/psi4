import pytest

import psi4
from os.path import isfile

pytestmark = [pytest.mark.psi, pytest.mark.api]

def test_serialize_wfn():
    """wfn serialization"""

    h2o = psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)

    psi4.set_options({'basis': "cc-pVDZ"})
    _, scf_wfn = psi4.energy('scf', return_wfn=True)

    # write the wavefunction to file
    scf_wfn.to_file('pytest_wfn')

    # alternatively store the dict representation of the wavefunction in memory
    wfn_dict = scf_wfn.to_file()

    assert isfile("pytest_wfn.npy")

    # read wavefunction from file
    wfn_new = psi4.core.Wavefunction.from_file('pytest_wfn')
    assert psi4.compare_wavefunctions(scf_wfn, wfn_new, label='Serialization Check(disk)')

    # make a wavefunction from the dict
    wfn_new2 = psi4.core.Wavefunction.from_file(wfn_dict)
    assert psi4.compare_wavefunctions(scf_wfn, wfn_new2, label='Serialization Check(dict)')


def test_restart_scf_serial_wfn():
    """scf restart from wfn file"""

    h2o = psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)

    psi4.set_options({'basis': "cc-pVDZ"})
    _, scf_wfn = psi4.energy('scf', return_wfn=True)
    scf_wfn.to_file('pytest_wfn')
    psi4.core.clean()
    psi4.set_options({'maxiter': 1})
    psi4.energy('scf', restart_file='pytest_wfn')
    psi4.core.clean()
    assert psi4.compare_values(-76.0266327341067125, psi4.variable('SCF TOTAL ENERGY'), 6, 'SCF energy')


def test_restart_scf_orbital_file():
    """wfn serialization"""

    h2o = psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)

    psi4.set_options({'basis': "cc-pVDZ"})
    _, scf_wfn = psi4.energy('scf', return_wfn=True, write_orbitals='my_mos')
    psi4.core.clean()
    psi4.set_options({'maxiter': 1})
    scf_wfn = psi4.energy('scf', restart_file='my_mos')
    assert psi4.compare_values(-76.0266327341067125, psi4.variable('SCF TOTAL ENERGY'), 6, 'SCF energy')


@pytest.mark.parametrize("name", ["traj180", "traj180.npy", "traj.180"])
def test_restart_scf_npy_name_with_180(name):
    """scf restart from an orbital file whose name contains 180"""

    geom = """
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """

    # orbitals from one molecule, restart under another name: scratch holds no file 180 for it
    psi4.geometry(geom, name="traj_step0")
    psi4.set_options({'basis': "cc-pVDZ"})
    _, scf_wfn = psi4.energy('scf', return_wfn=True)
    scf_wfn.to_file(name.removesuffix('.npy'))
    psi4.core.clean()
    psi4.geometry(geom, name="traj_step1")
    psi4.set_options({'maxiter': 1})
    psi4.energy('scf', restart_file=name)
    psi4.core.clean()
    assert psi4.compare_values(-76.0266327341067125, psi4.variable('SCF TOTAL ENERGY'), 6, 'SCF energy')


# H4 without symmetry, REKS(4,4)/6-31G HF
_h4 = """
units bohr
0 1
H  0.00 0.00 0.00
H  0.10 0.00 1.70
H  0.00 1.55 2.45
H -0.15 1.65 4.20
symmetry c1
no_com
no_reorient
"""
_h4_reks = {"basis": "6-31g", "scf_type": "pk", "reference": "reks", "reks": [4, 4],
            "e_convergence": 11, "d_convergence": 9}
_h4_window = ["HOMO-1", "HOMO", "LUMO", "LUMO+2"]


def _h4_rhf_seed(name):
    """Converged RHF orbitals of H4 in h4_rhf.npy; returns the molecule."""
    mol = psi4.geometry(_h4, name=name)
    psi4.set_options({"basis": "6-31g", "scf_type": "pk", "reference": "rhf"})
    _, rhf = psi4.energy("hf", molecule=mol, return_wfn=True)
    rhf.to_file("h4_rhf")
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.set_options(_h4_reks)
    return mol


@pytest.mark.parametrize("window", [True, False])
@pytest.mark.parametrize("driver,dertype,e_window,e_default", [
    pytest.param(psi4.gradient, 0, -1.618317239573, -1.782040920612, id="gradient-0"),
    pytest.param(psi4.hessian, 1, -1.618330099597, -1.782042117669, id="hessian-1"),
    pytest.param(psi4.hessian, 0, -1.618330099597, -1.782042117669, id="hessian-0"),
])
def test_reks_findif_guess(driver, dertype, e_window, e_default, window):
    """Undisplaced point and first displacement of a REKS finite difference: the undisplaced point alone reads
    restart_file and applies GUESS_ACTIVE_WINDOW, the displacement starts from its converged orbitals."""

    mol = _h4_rhf_seed("h4_findif")
    kwargs = {}
    if window:
        psi4.set_options({"guess_active_window": _h4_window})
        kwargs["restart_file"] = "h4_rhf.npy"

    # Full derivatives, max |analytic - finite difference of energies| with the window:
    # gradient 2.6e-6, Hessian (finite difference of analytic gradients) 4.4e-5.
    # g_fd = psi4.gradient("hf", molecule=mol, dertype=0, **kwargs).np
    # g = psi4.gradient("hf", molecule=mol, dertype=1, **kwargs).np
    # assert psi4.compare_values(g, g_fd, 5, "gradient: finite difference = analytic")
    # h_fd = psi4.hessian("hf", molecule=mol, dertype=0, **kwargs).np
    # h = psi4.hessian("hf", molecule=mol, dertype=1, **kwargs).np
    # assert psi4.compare_values(h, h_fd, 4, "Hessian: finite difference of energies = of gradients")

    plan = driver("hf", molecule=mol, dertype=dertype, return_plan=True, **kwargs)
    plan.task_list = dict(list(plan.task_list.items())[:2])
    plan.compute()
    reference, displaced = [task.result for task in plan.task_list.values()]

    e_ref, e_disp = (-1.618348037612, e_window) if window else (-1.782043729633, e_default)
    qcvars = displaced.extras["qcvars"]
    assert psi4.compare_values(e_ref, reference.extras["qcvars"]["CURRENT ENERGY"], 8, "undisplaced E_SA")
    assert psi4.compare_values(e_disp, qcvars["CURRENT ENERGY"], 8, "displaced E_SA")
    assert psi4.compare_values(e_disp, qcvars["SCF TOTAL ENERGIES"].flat[0], 6, "displaced E_SA, iteration 1")
    assert reference.stdout.count("GUESS READ: active window") == int(window)
    assert displaced.stdout.count("GUESS READ: active window") == 0


def test_reks_optimize_guess_active_window():
    """optimize() applies GUESS_ACTIVE_WINDOW to restart_file at the first step only."""

    mol = _h4_rhf_seed("h4_opt")
    psi4.set_options({"guess_active_window": _h4_window, "geom_maxiter": 2})
    with pytest.raises(psi4.OptimizationConvergenceError) as exc:
        psi4.optimize("hf", molecule=mol, restart_file="h4_rhf.npy")
    assert psi4.compare_values(-1.645191295, exc.value.wfn.energy(), 6, "E_SA of step 2")
