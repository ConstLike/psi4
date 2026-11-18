from pathlib import Path

from addons import *

@ctest_labeler("quick;reks")
def test_reks_env_state_energy():
    ctest_runner(__file__, extra_infiles=[str(Path(__file__).resolve().parent.parent / "reks-spin-sectors" / "h4_bent.json")])
