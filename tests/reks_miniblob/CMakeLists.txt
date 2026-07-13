# reks_miniblob: C++ unit tests over synthetic v4 catalog mini-blobs (the T-W2 family).
# The executable and its authored blob data are built by the psi4-core inner project
# (psi4/src/psi4/libscf_solver); the paths below follow the superbuild's
# ExternalProject layout.
set(_miniblob_dir
    ${PROJECT_BINARY_DIR}/psi4-core-prefix/src/psi4-core-build/src/psi4/libscf_solver)
set(_miniblob_bin ${_miniblob_dir}/reks_miniblob_test)
set(_miniblob_data ${_miniblob_dir}/reks_miniblob_data)

foreach(_mode w2a w2b w2c w2d caps relabel simplex)
  add_test(NAME reks_miniblob_${_mode}
           COMMAND ${_miniblob_bin} ${_mode} ${_miniblob_data})
  set_tests_properties(reks_miniblob_${_mode} PROPERTIES LABELS "psi;reks;miniblob")
endforeach()
