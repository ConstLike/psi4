include(TestingMacros)

file(COPY
    c2h4_reks22_grad_dfsg1_R1.339.json
    c2h4_reks22_grad_dfsg1_R1.800.json
    c2h4_reks22_grad_dfsg1_R2.320.json
    c2h4_reks22_grad_dfsg1_R3.200.json
    c2h4_reks44_grad_dfsg1_R1.339.json
    c2h4_reks44_grad_dfsg1_R1.800.json
    c2h4_reks44_grad_dfsg1_R2.320.json
    c2h4_reks44_grad_dfsg1_R3.200.json
    DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-c2h4-grad-sa "psi;quicktests;reks")
