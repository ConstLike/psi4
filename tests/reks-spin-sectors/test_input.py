from addons import *

@ctest_labeler("quick;reks")
def test_reks_spin_sectors():
    ctest_runner(__file__, extra_infiles=["h4_bent.json", "h6_R2.000_6-31g.json"])
