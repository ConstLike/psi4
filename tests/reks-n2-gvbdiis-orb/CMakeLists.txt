include(TestingMacros)

file(COPY n2_rks_bhhlyp.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-n2-gvbdiis-orb "psi;quicktests;reks")
