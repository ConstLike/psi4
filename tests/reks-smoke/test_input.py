from addons import *

@ctest_labeler("quick;smoke;reks")
def test_reks_smoke():
    ctest_runner(__file__)
