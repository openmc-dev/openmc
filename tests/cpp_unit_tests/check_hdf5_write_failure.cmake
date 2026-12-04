# Run in a separate process because fatal_error terminates the executable.
set(filename "test_hdf5_write_failure_${MODE}.h5")
file(REMOVE "${filename}")
execute_process(COMMAND "${TEST_EXE}" "${MODE}"
  RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 30)
file(REMOVE "${filename}")
if(NOT result MATCHES "^-?[0-9]+$" OR result EQUAL 0)
  message(FATAL_ERROR "Expected a nonzero exit status, got ${result}: ${output}${error}")
endif()
if(NOT error MATCHES "Failed to write HDF5 ${MODE} \"test_${MODE}\"")
  message(FATAL_ERROR "Expected OpenMC's write-failure diagnostic: ${output}${error}")
endif()
