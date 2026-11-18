include(TestingMacros)

file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../reks-spin-sectors/h4_bent.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-env-state-refusals "psi;quicktests;reks")
