list(APPEND sources
  cuhf.cc
  frac.cc
  hf.cc
  mom.cc
  reks.cc
  reks_arch.cc
  reks_cassette.cc
  reks_rdm.cc
  reks_scf.cc
  reks_si.cc
  reks_naturals.cc
  reks_report.cc
  reks_objectives.cc
  reks_grad_arch.cc
  reks_cpreks.cc
  reks_response.cc
  reks_reel.cc
  reks_fon_relax.cc
  reks_si_types.cc
  reks_stage.cc
  rhf.cc
  rohf.cc
  sad.cc
  uhf.cc
  )
# REKS catalog blobs are runtime data (offset-ABI reks_catalog/*.bin loaded by make_catalog
# from the data dir), no longer compiled C++. Install every blob to the data dir; a new
# variant needs only its .bin dropped into reks_catalog/ -- no CMake edit (glob install).
# Use CMAKE_INSTALL_DATADIR (win-conda remaps "share"). Keep the blobs in THIS source dir,
# NOT under share/psi4/ source, whose bulk install excludes *.bin (psi4/CMakeLists.txt).
install(DIRECTORY reks_catalog/
        DESTINATION ${CMAKE_INSTALL_DATADIR}/psi4/reks_catalog
        FILES_MATCHING PATTERN "*.bin")

# Single-source REKS catalog-blob layout fingerprint: gen_layout_hash.py derives
# REKS_LAYOUT_FINGERPRINT from reks_layout.json; reks_arch.h includes the generated header
# for the value-record bit widths and reks_arch.cc pins the fingerprint, while the ssr2
# generator stamps the same value into each .bin (fail-closed at load). Because the include sits in
# a header, the generated directory travels with the target: scfgrad reaches reks_arch.h
# through reks.h and needs it too.
set(_reks_layout_hash_h ${CMAKE_CURRENT_BINARY_DIR}/reks_layout_hash.h)
add_custom_command(
  OUTPUT ${_reks_layout_hash_h}
  COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gen_layout_hash.py --header
          ${CMAKE_CURRENT_SOURCE_DIR}/reks_catalog/reks_layout.json ${_reks_layout_hash_h}
  DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/gen_layout_hash.py
          ${CMAKE_CURRENT_SOURCE_DIR}/reks_catalog/reks_layout.json
  COMMENT "Generating reks_layout_hash.h from reks_layout.json"
  VERBATIM)
add_custom_target(reks_layout_hash DEPENDS ${_reks_layout_hash_h})

psi4_add_module(lib scf_solver sources)
add_dependencies(scf_solver reks_layout_hash)
target_include_directories(scf_solver PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}
                                      PUBLIC  ${CMAKE_CURRENT_BINARY_DIR})

# reks_miniblob: standalone unit-test driver over synthetic catalog mini-blobs
# (T-W2 family + the loader's fail-closed cap cases). The blobs are authored at
# build time by reks_miniblob_author.py into reks_miniblob_data/.
add_executable(reks_miniblob_test reks_miniblob_test.cc)
target_include_directories(reks_miniblob_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
target_link_libraries(reks_miniblob_test PRIVATE scf_solver psi4util options psio tgt::lapack)
set(_reks_miniblob_data ${CMAKE_CURRENT_BINARY_DIR}/reks_miniblob_data)
add_custom_command(
  OUTPUT ${_reks_miniblob_data}/caps/cases.txt
  COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/reks_miniblob_author.py
          ${_reks_miniblob_data}
  DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/reks_miniblob_author.py
          ${CMAKE_CURRENT_SOURCE_DIR}/gen_layout_hash.py
          ${CMAKE_CURRENT_SOURCE_DIR}/reks_catalog/reks_layout.json
  COMMENT "Authoring reks_miniblob synthetic mini-blobs"
  VERBATIM)
add_custom_target(reks_miniblob_data ALL DEPENDS ${_reks_miniblob_data}/caps/cases.txt)
add_dependencies(reks_miniblob_test reks_miniblob_data)

if(ENABLE_GTFOCK)
    add_dependencies(scf_solver INTERFACE GTFockInt GTFockCInt)
endif()

target_link_libraries(scf_solver PUBLIC diis)

if(TARGET ECPINT::ecpint)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_ecpint
    )
  target_link_libraries(scf_solver
    PUBLIC
      ECPINT::ecpint
    )
endif()

if(TARGET gauxc::gauxc)
  target_include_directories(scf_solver
    PUBLIC
      $<TARGET_PROPERTY:gauxc::gauxc,INTERFACE_INCLUDE_DIRECTORIES>
    )
endif()

if(TARGET BrianQC::static_wrapper)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_BrianQC
    )
  target_include_directories(scf_solver
    PUBLIC
      $<TARGET_PROPERTY:BrianQC::static_wrapper,INTERFACE_INCLUDE_DIRECTORIES>
    )
endif()

if(TARGET OpenOrbitalOptimizer::OpenOrbitalOptimizer)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_OpenOrbitalOptimizer
    )
  target_link_libraries(scf_solver
    PUBLIC
      OpenOrbitalOptimizer::OpenOrbitalOptimizer
    )
endif()
