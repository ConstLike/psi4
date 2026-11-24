include(TestingMacros)

file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../reks-spin-sectors/h4_bent.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../reks-c2h4-grad-sa/c2h4_reks44_grad_dfsg1_R2.320.json DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_regression_test(reks-env-state-grad "psi;quicktests;reks")
