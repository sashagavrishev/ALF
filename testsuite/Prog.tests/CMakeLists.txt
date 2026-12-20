cmake_minimum_required(VERSION 3.5...4.2)
Project(matmod.tests C Fortran)

# add_executable(1-copy-sel-rows 1-copy-sel-rows.F90)
# add_executable(2-copy-sel-columns 2-copy-sel-columns.F90)
# add_executable(3-opmult 3-opmult.F90)
# add_executable(4-opmultct 4-opmultct.F90)
# add_executable(6-opexpmult-1 6-opexpmult-1.F90)
# add_executable(6-opexpmult-2 6-opexpmult-2.F90)
# add_executable(7-opexpmultct-1 7-opexpmultct-1.F90)
# add_executable(7-opexpmultct-2 7-opexpmultct-2.F90)
#add_executable(8-scalematrix-1 8-scalematrix-1.F90)
#add_executable(8-scalematrix-2 8-scalematrix-2.F90)
add_executable(9-Op-Phase 9-Op-Phase.F90)
add_executable(10-Op-mmultL 10-Op-mmultL.F90)
add_executable(11-Op-mmultR 11-Op-mmultR.F90)
add_executable(13-Op-Wrapup 13-Op-Wrapup.F90)
add_executable(14-Op-Wrapdo 14-Op-Wrapdo.F90)
add_executable(15-cgr 15-cgr.F90)
add_executable(16-get-blocks 16-get-blocks.F90)
add_executable(17-solve-extended-system 17-solve-extended-system.F90)
add_executable(18-ul-update-matrices 18-ul-update-matrices.F90)
add_executable(19-ur-update-matrices 19-ur-update-matrices.F90)
add_executable(20-qdrp 20-qdrp.F90)
add_executable(21-Op-make 21-Op-make.F90)
add_executable(22-sl-mat-mults 21-sl-mat-mults.F90)
add_executable(23-cgrp 23-cgrp.F90)
add_executable(24-udv 24-udv.F90)
add_executable(25-assign-UDV-state 25-assign-UDV-state.F90)
add_executable(26-Test-Polymorphic-Fortran 26-Test-Polymorphic-Fortran.F90)
add_executable(27-Op-mmultL-m1.F90 27-Op-mmultL-m1.F90)
add_executable(28-Op-validate 28-Op-validate.F90)
add_executable(29-Op-validate-hermitian-fail 29-Op-validate-hermitian-fail.F90)
add_executable(30-Op-validate-type-fail 30-Op-validate-type-fail.F90)
add_executable(31-Op-validate-projector-fail 31-Op-validate-projector-fail.F90)
add_executable(32-Op-validate-1x1-fail 32-Op-validate-1x1-fail.F90)
add_executable(33-Op-equal 33-Op-equal.F90)
add_executable(34-Op-V-symm-pass 34-Op-V-symm-pass.F90)
add_executable(35-Op-V-symm-fail 35-Op-V-symm-fail.F90)
add_executable(45-Op-V-symm-support 45-Op-V-symm-support.F90)
add_executable(36-delayed-panels 36-delayed-panels.F90)
add_executable(37-delayed-wrap 37-delayed-wrap.F90)
add_executable(38-delayed-update 38-delayed-update.F90)
add_executable(40-delayed-depth-cap 40-delayed-depth-cap.F90)
add_executable(41-delayed-alloc-fail 41-delayed-alloc-fail.F90)
add_executable(42-delayed-probe-pick 42-delayed-probe-pick.F90)
add_executable(43-delayed-probe-log 43-delayed-probe-log.F90)
add_executable(44-lowrank-vertex 44-lowrank-vertex.F90)
add_executable(46-bloch-hopping 46-bloch-hopping.F90)
add_executable(47-hop-transform-select 47-hop-transform-select.F90)
add_executable(48-env-parse 48-env-parse.F90)
# set(operatorparts 1-copy-sel-rows 2-copy-sel-columns 3-opmult 4-opmultct 5-FillExpOps 6-opexpmult-1 6-opexpmult-2 7-opexpmultct-1 7-opexpmultct-2 9-Op-Phase 10-Op-mmultL 11-Op-mmultR 13-Op-Wrapup 14-Op-Wrapdo 21-Op-make 22-sl-mat-mults)
set(operatorparts 9-Op-Phase 10-Op-mmultL 11-Op-mmultR 13-Op-Wrapup 14-Op-Wrapdo 21-Op-make 22-sl-mat-mults 26-Test-Polymorphic-Fortran 27-Op-mmultL-m1.F90 28-Op-validate 29-Op-validate-hermitian-fail 30-Op-validate-type-fail 31-Op-validate-projector-fail 32-Op-validate-1x1-fail 33-Op-equal 34-Op-V-symm-pass 35-Op-V-symm-fail 37-delayed-wrap 44-lowrank-vertex 45-Op-V-symm-support 46-bloch-hopping)
set(cgr2_2tests 16-get-blocks 17-solve-extended-system)
#set(cgr2_1tests 8-scalematrix-1 8-scalematrix-2)
set(cgr1tests 15-cgr 20-qdrp 23-cgrp)
set(udvstatetests 18-ul-update-matrices 19-ur-update-matrices 24-udv 25-assign-UDV-state)
set(delayedtests 36-delayed-panels 38-delayed-update 40-delayed-depth-cap 41-delayed-alloc-fail 42-delayed-probe-pick 43-delayed-probe-log)
set(progtests ${operatorparts} ${delayedtests} ${cgr1tests} ${cgr2_1tests} ${cgr2_2tests} ${udvstatetests} 48-env-parse)


foreach(iter ${operatorparts})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Operator_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Fields_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/env_mod.o)
endforeach(iter)
target_link_libraries(48-env-parse ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/env_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/instrument_mod.o)
# Ahead of LIB_LIST, so a linker that scans archives once still resolves these objects.
target_link_libraries(46-bloch-hopping ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/BlochExpOpT_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/OpTTypes_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ContainerElementBase_mod.o)

# Hop_mod reads Op_T and the flavours from Hamiltonian_main, which pulls in every
# Hamiltonian, so this test links the whole program but main.o.
file(GLOB hop_select_objs ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/*.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Hamiltonians/*.o)
list(FILTER hop_select_objs EXCLUDE REGEX "/main\\.o$")
if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Hop_mod.o)
  message(FATAL_ERROR "47-hop-transform-select needs the program objects: build ALF before configuring the testsuite")
endif()
target_link_libraries(47-hop-transform-select ${hop_select_objs})
target_include_directories(47-hop-transform-select PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
target_include_directories(47-hop-transform-select PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
foreach(iflag ${FLAG_LIST})
  target_compile_options(47-hop-transform-select PRIVATE ${iflag})
endforeach(iflag)
target_link_libraries(47-hop-transform-select ${LIB_LIST})

foreach(iter ${delayedtests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/delayed_update_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Operator_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Fields_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/env_mod.o)
endforeach(iter)

foreach(iter ${cgr2_2tests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr2_2_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
endforeach(iter)

#foreach(iter ${cgr2_1tests})
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr2_1.o)
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP.o)
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr1.o)
#endforeach(iter)

foreach(iter ${cgr1tests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr1_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
endforeach(iter)

foreach(iter ${udvstatetests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
endforeach(iter)


foreach(iter ${progtests})
  foreach(iflag ${FLAG_LIST})
    target_compile_options(${iter} PRIVATE ${iflag})
  endforeach(iflag)
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
  target_link_libraries(${iter} ${LIB_LIST})
endforeach(iter)


target_include_directories(26-Test-Polymorphic-Fortran PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
target_link_libraries(26-Test-Polymorphic-Fortran ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/OpTTypes_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/DynamicMatrixArray_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ContainerElementBase_mod.o)
foreach(iflag ${FLAG_LIST})
  target_compile_options(26-Test-Polymorphic-Fortran PRIVATE ${iflag})
endforeach(iflag)

enable_testing()
# add_test(1-copy-sel-rows 1-copy-sel-rows)
# add_test(2-copy-sel-columns 2-copy-sel-columns)
# add_test(3-opmult 3-opmult)
# add_test(4-opmultct 4-opmultct)
# add_test(6-opexpmult-1 6-opexpmult-1)
# add_test(6-opexpmult-2 6-opexpmult-2)
# add_test(7-opexpmultct-1 7-opexpmultct-1)
# add_test(7-opexpmultct-2 7-opexpmultct-2)
#add_test(8-scalematrix-1 8-scalematrix-1)
#add_test(8-scalematrix-2 8-scalematrix-2)
add_test(9-Op-Phase 9-Op-Phase)
add_test(10-Op-mmultL 10-Op-mmultL)
add_test(11-Op-mmultR 11-Op-mmultR)
add_test(13-Op-Wrapup 13-Op-Wrapup)
#set_tests_properties(13-Op-Wrapup PROPERTIES WILL_FAIL TRUE)
add_test(14-Op-Wrapdo 14-Op-Wrapdo)
add_test(15-cgr 15-cgr)
add_test(16-get-blocks 16-get-blocks)
add_test(17-solve-extended-system 17-solve-extended-system)
add_test(18-ul-update-matrices 18-ul-update-matrices)
add_test(19-ur-update-matrices 19-ur-update-matrices)
add_test(20-qdrp 20-qdrp)
add_test(21-Op-make 21-Op-make)
add_test(22-sl-mat-mults 22-sl-mat-mults)
add_test(23-cgrp 23-cgrp)
add_test(24-udv 24-udv)
add_test(25-assign-UDV-state 25-assign-UDV-state)
add_test(26-Test-Polymorphic-Fortran 26-Test-Polymorphic-Fortran)
add_test(27-Op-mmultL-m1.F90 27-Op-mmultL-m1.F90)
add_test(28-Op-validate 28-Op-validate)
add_test(29-Op-validate-hermitian-fail 29-Op-validate-hermitian-fail)
set_tests_properties(29-Op-validate-hermitian-fail PROPERTIES WILL_FAIL TRUE)
add_test(30-Op-validate-type-fail 30-Op-validate-type-fail)
set_tests_properties(30-Op-validate-type-fail PROPERTIES WILL_FAIL TRUE)
add_test(31-Op-validate-projector-fail 31-Op-validate-projector-fail)
set_tests_properties(31-Op-validate-projector-fail PROPERTIES WILL_FAIL TRUE)
add_test(32-Op-validate-1x1-fail 32-Op-validate-1x1-fail)
set_tests_properties(32-Op-validate-1x1-fail PROPERTIES WILL_FAIL TRUE)
add_test(33-Op-equal 33-Op-equal)
add_test(34-Op-V-symm-pass 34-Op-V-symm-pass)
add_test(35-Op-V-symm-fail 35-Op-V-symm-fail)
set_tests_properties(35-Op-V-symm-fail PROPERTIES WILL_FAIL TRUE)
add_test(45-Op-V-symm-support 45-Op-V-symm-support)

add_test(36-delayed-panels 36-delayed-panels)
# delay_alloc is a no-op without this, and every assertion in the test would then
# pass vacuously; the test checks the depth on entry and refuses if it is unset.
set_tests_properties(36-delayed-panels PROPERTIES ENVIRONMENT "ALF_DELAY_K=8")

add_test(37-delayed-wrap 37-delayed-wrap)

add_test(38-delayed-update 38-delayed-update)
# Same reason as 36, and the same depth: the test's step count is chosen against
# k = 8 so that every rank both flushes and ends holding a partial panel.
set_tests_properties(38-delayed-update PROPERTIES ENVIRONMENT "ALF_DELAY_K=8")

# One run per ALF_DELAY_K, each passing the depth delay_resolve should return at
# the test's Ndim = 16 and whether delay_log should report a cap: huge(0), which
# overflowed kmax + dmax before the cap, one past Ndim, Ndim itself, and a depth
# below it, which must pass through untouched. The keywords are read in any case:
# the formula gives 8 at Ndim = 16, and -1 skips the check of the probe's depth.
foreach(case "huge;2147483647;16;1" "above;17;16;1" "at;16;16;0" "below;9;9;0" "formula-upper;FORMULA;8;0" "auto-mixed;Auto;-1;0")
  list(GET case 0 name)
  list(GET case 1 request)
  list(GET case 2 expected)
  list(GET case 3 capped)
  add_test(40-delayed-depth-cap-${name} 40-delayed-depth-cap ${expected} ${capped})
  set_tests_properties(40-delayed-depth-cap-${name} PROPERTIES ENVIRONMENT "ALF_DELAY_K=${request}")
endforeach()

# A value that is neither a keyword nor an integer >= 0 stops the run.
foreach(case "negative;-1" "list;8,16" "word;eight")
  list(GET case 0 name)
  list(GET case 1 request)
  add_test(40-delayed-depth-cap-bad-${name} 40-delayed-depth-cap 0 0)
  set_tests_properties(40-delayed-depth-cap-bad-${name} PROPERTIES ENVIRONMENT "ALF_DELAY_K=${request}"
                       PASS_REGULAR_EXPRESSION "ALF_DELAY_K must be one of auto or formula, or an integer >= 0, got \"${request}\"")
endforeach()

# Passes on the guard's own message, not on the exit status: the runtime's
# generic abort would also exit non-zero, and must not count as a pass.
add_test(41-delayed-alloc-fail 41-delayed-alloc-fail)
set_tests_properties(41-delayed-alloc-fail PROPERTIES
                     PASS_REGULAR_EXPRESSION "delay_alloc: cannot allocate the panels")

add_test(42-delayed-probe-pick 42-delayed-probe-pick)

add_test(44-lowrank-vertex 44-lowrank-vertex)

add_test(46-bloch-hopping 46-bloch-hopping)
# An argument smaller than the projector reaches must stop with the bound message.
add_test(46-bloch-hopping-bound 46-bloch-hopping bound)
set_tests_properties(46-bloch-hopping-bound PROPERTIES
                     PASS_REGULAR_EXPRESSION "largest projector index")

# One run per ALF_HOP_TRANSFORM value; the argument is the mode the run must see.
# Mixed case checks that the value is read case-insensitively, and an empty or blank value is auto.
foreach(case "dense;Dense;dense" "fft;fft;fft" "fft-upper;FFT;fft" "auto-empty;;auto" "auto-blank;  ;auto" "auto-upper;AUTO;auto")
  list(GET case 0 name)
  list(GET case 1 value)
  list(GET case 2 expect)
  add_test(47-hop-transform-select-${name} 47-hop-transform-select ${expect})
  set_tests_properties(47-hop-transform-select-${name} PROPERTIES ENVIRONMENT "ALF_HOP_TRANSFORM=${value}")
endforeach()
# A forced fft must stop on an operator the element refuses, not run it dense.
add_test(47-hop-transform-select-refuse 47-hop-transform-select refuse)
set_tests_properties(47-hop-transform-select-refuse PROPERTIES ENVIRONMENT "ALF_HOP_TRANSFORM=fft"
                     PASS_REGULAR_EXPRESSION "cannot use the Bloch transform: off-diagonal part of Op%O is not block circulant")
# Any other value stops the run.
add_test(47-hop-transform-select-invalid 47-hop-transform-select dense)
set_tests_properties(47-hop-transform-select-invalid PROPERTIES ENVIRONMENT "ALF_HOP_TRANSFORM=sparse"
                     PASS_REGULAR_EXPRESSION "ALF_HOP_TRANSFORM must be one of dense, fft or auto, got \"sparse\"")

# The real probe, so the choice it makes is the machine's; the test checks only
# what holds either way.
add_test(43-delayed-probe-log 43-delayed-probe-log)
set_tests_properties(43-delayed-probe-log PROPERTIES ENVIRONMENT "ALF_DELAY_K=auto")

# The shared environment grammar: the parser tables, then one run per reader and
# value. A test-only name keeps the runs clear of every real switch.
add_test(48-env-parse 48-env-parse)
foreach(case "unset-on;;1;1" "unset-off;;0;0" "yes;  YES ;0;1" "off;Off;1;0" "blank;  ;1;1")
  list(GET case 0 name)
  list(GET case 1 value)
  list(GET case 2 default)
  list(GET case 3 expect)
  add_test(48-env-parse-logical-${name} 48-env-parse logical ${default} ${expect})
  set_tests_properties(48-env-parse-logical-${name} PROPERTIES ENVIRONMENT "ALF_ENV_TEST_FLAG=${value}")
endforeach()
foreach(case "two;2" "minus-one;-1" "word;maybe")
  list(GET case 0 name)
  list(GET case 1 value)
  add_test(48-env-parse-logical-bad-${name} 48-env-parse logical 0 0)
  set_tests_properties(48-env-parse-logical-bad-${name} PROPERTIES ENVIRONMENT "ALF_ENV_TEST_FLAG=${value}"
                       PASS_REGULAR_EXPRESSION "ALF_ENV_TEST_FLAG must be one of 0/off/false/no or 1/on/true/yes, got \"${value}\"")
endforeach()
string(REPEAT "1" 65 too_long)
add_test(48-env-parse-logical-too-long 48-env-parse logical 0 0)
set_tests_properties(48-env-parse-logical-too-long PROPERTIES ENVIRONMENT "ALF_ENV_TEST_FLAG=${too_long}"
                     PASS_REGULAR_EXPRESSION "ALF_ENV_TEST_FLAG must be at most 64 characters")

foreach(case "unset;;3;0;3" "plus; +7 ;3;0;7" "zero;0;3;0;0" "at-minimum;5;3;5;5")
  list(GET case 0 name)
  list(GET case 1 value)
  list(GET case 2 default)
  list(GET case 3 minimum)
  list(GET case 4 expect)
  add_test(48-env-parse-integer-${name} 48-env-parse integer ${default} ${minimum} ${expect})
  set_tests_properties(48-env-parse-integer-${name} PROPERTIES ENVIRONMENT "ALF_ENV_TEST_INT=${value}")
endforeach()
foreach(case "negative;-1" "pair;1 2" "suffix;8x" "exponent;1e3")
  list(GET case 0 name)
  list(GET case 1 value)
  add_test(48-env-parse-integer-bad-${name} 48-env-parse integer 3 0 3)
  set_tests_properties(48-env-parse-integer-bad-${name} PROPERTIES ENVIRONMENT "ALF_ENV_TEST_INT=${value}"
                       PASS_REGULAR_EXPRESSION "ALF_ENV_TEST_INT must be an integer >= 0, got \"${value}\"")
endforeach()

foreach(case "unset;;2" "upper;GAMMA;3" "alpha;alpha;1")
  list(GET case 0 name)
  list(GET case 1 value)
  list(GET case 2 expect)
  add_test(48-env-parse-keyword-${name} 48-env-parse keyword ${expect})
  set_tests_properties(48-env-parse-keyword-${name} PROPERTIES ENVIRONMENT "ALF_ENV_TEST_WORD=${value}")
endforeach()
add_test(48-env-parse-keyword-bad 48-env-parse keyword 0)
set_tests_properties(48-env-parse-keyword-bad PROPERTIES ENVIRONMENT "ALF_ENV_TEST_WORD=delta"
                     PASS_REGULAR_EXPRESSION "ALF_ENV_TEST_WORD must be one of alpha, beta or gamma, got \"delta\"")
add_test(48-env-parse-keyint-number 48-env-parse keyint 0 12)
set_tests_properties(48-env-parse-keyint-number PROPERTIES ENVIRONMENT "ALF_ENV_TEST_WORD=12")
add_test(48-env-parse-keyint-word 48-env-parse keyint 2 0)
set_tests_properties(48-env-parse-keyint-word PROPERTIES ENVIRONMENT "ALF_ENV_TEST_WORD=Beta")
add_test(48-env-parse-keyint-bad 48-env-parse keyint 0 0)
set_tests_properties(48-env-parse-keyint-bad PROPERTIES ENVIRONMENT "ALF_ENV_TEST_WORD=-3"
                     PASS_REGULAR_EXPRESSION "ALF_ENV_TEST_WORD must be one of alpha, beta or gamma, or an integer >= 0, got \"-3\"")

# ALF_INSTRUMENT is a boolean like the others.
foreach(case "unset;;0" "yes;yes;1" "zero;0;0")
  list(GET case 0 name)
  list(GET case 1 value)
  list(GET case 2 expect)
  add_test(48-env-parse-instrument-${name} 48-env-parse instrument ${expect})
  set_tests_properties(48-env-parse-instrument-${name} PROPERTIES ENVIRONMENT "ALF_INSTRUMENT=${value}")
endforeach()
add_test(48-env-parse-instrument-bad 48-env-parse instrument 0)
set_tests_properties(48-env-parse-instrument-bad PROPERTIES ENVIRONMENT "ALF_INSTRUMENT=-1"
                     PASS_REGULAR_EXPRESSION "ALF_INSTRUMENT must be one of 0/off/false/no or 1/on/true/yes, got \"-1\"")
