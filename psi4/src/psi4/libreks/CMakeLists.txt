list(APPEND sources
  reks_analysis.cc
  reks_arch.cc
  reks_cassette.cc
  reks_cpreks.cc
  reks_davidson.cc
  reks_dress.cc
  reks_ekt.cc
  reks_env_response.cc
  reks_fon_relax.cc
  reks_fon_step.cc
  reks_grad_arch.cc
  reks_gvb_driver.cc
  reks_heff.cc
  reks_input.cc
  reks_naturals.cc
  reks_objectives.cc
  reks_population.cc
  reks_properties.cc
  reks_rdm.cc
  reks_reel.cc
  reks_report.cc
  reks_response.cc
  reks_scf.cc
  reks_si.cc
  reks_si_types.cc
  reks_stage.cc
  reks_trah.cc
  reks_xc.cc
  reks_xc_mo.cc
  )

# reks_arch.cc and reks_stage.cc include <windows.h> under MSVC/clang-cl; its macros stay out of
# the other unity sources.
set_source_files_properties(reks_arch.cc reks_stage.cc PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)

# REKS_LAYOUT_FINGERPRINT derived from reks_layout.json; reks_arch.h includes the generated header
# (frame-of-reference block size), so its directory is a PUBLIC include of the target. The blob
# generator stamps the same fingerprint into each .bin (fail-closed at load).
set(_reks_layout_json ${PROJECT_SOURCE_DIR}/share/psi4/reks_catalog/reks_layout.json)
set(_reks_layout_hash_h ${CMAKE_CURRENT_BINARY_DIR}/reks_layout_hash.h)
add_custom_command(
  OUTPUT ${_reks_layout_hash_h}
  COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gen_layout_hash.py --header
          ${_reks_layout_json} ${_reks_layout_hash_h}
  DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/gen_layout_hash.py
          ${_reks_layout_json}
  COMMENT "Generating reks_layout_hash.h from reks_layout.json"
  VERBATIM)
add_custom_target(reks_layout_hash DEPENDS ${_reks_layout_hash_h})

psi4_add_module(lib reks sources)
add_dependencies(reks reks_layout_hash)
target_include_directories(reks PUBLIC ${CMAKE_CURRENT_BINARY_DIR})

# mints and fock export the USING_* definitions that change their headers
target_link_libraries(reks PRIVATE mints fock)
