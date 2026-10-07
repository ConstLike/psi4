from pathlib import Path

from addons import *

@ctest_labeler("quick;reks")
def test_reks_state_props_c2h4():
    ctest_runner(__file__, extra_infiles=[
        str(Path(__file__).parent.parent / "reks-c2h4-grad-sa" / "c2h4_reks44_grad_dfsg1_R2.320.json"),
    ])
