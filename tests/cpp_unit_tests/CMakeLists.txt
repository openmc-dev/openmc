set(TEST_NAMES
  test_atomic_mass
  test_distribution
  test_field
  test_file_utils
  test_sparse_matrix
  test_tally
  test_interpolate
  test_math
  test_mcpl_stat_sum
  test_mesh
  test_photon
  test_ray
  test_region
  test_scattdata
  test_surface
  test_tensor
  test_geometry
  # Add additional unit test files here
)

foreach(test ${TEST_NAMES})
  add_executable(${test} ${test}.cpp)
  target_link_libraries(${test} Catch2::Catch2WithMain libopenmc_test)
  add_test(NAME ${test} COMMAND ${test} WORKING_DIRECTORY ${UNIT_TEST_BIN_OUTPUT_DIR})

  # Catch2 uses exit code 4 when all test cases in a binary are skipped. Treat
  # that result as a skipped CTest test rather than a failure when an optional
  # dependency is unavailable.
  set_tests_properties(${test} PROPERTIES SKIP_RETURN_CODE 4)
endforeach()

if(OPENMC_USE_XDG)
  target_compile_definitions(test_mesh PRIVATE OPENMC_XDG_ENABLED)
endif()

# fatal_error terminates the process and calls MPI_Abort in MPI builds.
if(NOT OPENMC_USE_MPI)
  add_executable(test_hdf5_close test_hdf5_close.cpp)
  target_link_libraries(test_hdf5_close libopenmc_test)
  foreach(mode file dataset roundtrip)
    add_test(NAME test_hdf5_close_${mode}
      COMMAND ${CMAKE_COMMAND}
        -DTEST_EXE=$<TARGET_FILE:test_hdf5_close>
        -DMODE=${mode}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/check_hdf5_close.cmake)
  endforeach()
endif()
