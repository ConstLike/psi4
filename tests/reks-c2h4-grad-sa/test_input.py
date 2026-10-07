from addons import *

@ctest_labeler("quick;reks")
def test_reks_c2h4_grad_sa():
    ctest_runner(__file__, extra_infiles=[
        "c2h4_reks22_grad_dfsg1_R1.339.json",
        "c2h4_reks22_grad_dfsg1_R1.800.json",
        "c2h4_reks22_grad_dfsg1_R2.320.json",
        "c2h4_reks22_grad_dfsg1_R3.200.json",
        "c2h4_reks44_grad_dfsg1_R1.339.json",
        "c2h4_reks44_grad_dfsg1_R1.800.json",
        "c2h4_reks44_grad_dfsg1_R2.320.json",
        "c2h4_reks44_grad_dfsg1_R3.200.json",
    ])
