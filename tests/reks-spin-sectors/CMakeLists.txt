include(TestingMacros)

file(COPY h4_bent.json h6_R2.000_6-31g.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-spin-sectors "psi;quicktests;reks")
