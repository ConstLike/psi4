from pathlib import Path

from addons import *

@ctest_labeler("quick;reks")
def test_reks_si_davidson():
    ctest_runner(__file__, extra_infiles=[str(Path(__file__).parent.parent / "reks-spin-sectors" / "h6_R2.000_6-31g.json")])
