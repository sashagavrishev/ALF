cmake_minimum_required(VERSION 3.5...4.2)
Project(operator_dump.tests NONE)

enable_testing()

# Drives the finished Prog/ALF.out in a plain run directory, like
# delayed.tests, so it is opt-in for the same reason: set ALF_TEST_OPERATOR_DUMP
# on a noMPI build. The content check uses $PYTHON (default python3) with h5py.
if(DEFINED ENV{ALF_TEST_OPERATOR_DUMP})
  add_test(NAME 45-operator-dump
           COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/operator_dump.sh
                      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                      ${CMAKE_CURRENT_SOURCE_DIR}
                      ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(45-operator-dump PROPERTIES SKIP_RETURN_CODE 77)
endif()
