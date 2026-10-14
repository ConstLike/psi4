include(TestingMacros)

file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../reks-spin-sectors/h6_R2.000_6-31g.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-si-davidson "psi;quicktests;reks")
