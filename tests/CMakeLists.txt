cmake_minimum_required(VERSION 3.12)

project(Cosserat_tests LANGUAGES CXX)

find_package(Sofa.Testing REQUIRED)

add_executable(Cosserat_fast_cpp_tests
  fast/ShellFrameMappingConsistencyTest.cpp
)
target_link_libraries(Cosserat_fast_cpp_tests PRIVATE Cosserat Sofa.Testing)
target_include_directories(Cosserat_fast_cpp_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)

add_test(NAME Cosserat.Fast.Cpp COMMAND Cosserat_fast_cpp_tests)
set_tests_properties(Cosserat.Fast.Cpp PROPERTIES LABELS "fast" TIMEOUT 60)

if(TARGET runSofa)
  set(COSSERAT_RUNSOFA_EXECUTABLE "$<TARGET_FILE:runSofa>")
else()
  find_program(COSSERAT_RUNSOFA_EXECUTABLE NAMES runSofa REQUIRED)
endif()

function(cosserat_add_runsofa_test test_name scene_file steps labels)
  add_test(
    NAME ${test_name}
    COMMAND "${COSSERAT_RUNSOFA_EXECUTABLE}" -g batch -n ${steps} "${scene_file}"
  )
  set_tests_properties(${test_name} PROPERTIES LABELS "${labels}" TIMEOUT 90)
endfunction()

set(COSSERAT_TEST_ROOT ${CMAKE_CURRENT_SOURCE_DIR})
set(COSSERAT_TUTORIAL_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/../tutorials)
set(COSSERAT_SHELL_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/../cosserat_shell)

cosserat_add_runsofa_test(
  Cosserat.Fast.ComponentRegistration
  ${COSSERAT_TEST_ROOT}/fast/TestComponentRegistration.py
  1
  fast
)
cosserat_add_runsofa_test(
  Cosserat.Fast.ShellFrameMappingJacobian
  ${COSSERAT_TEST_ROOT}/TestShellFrameMapping.py
  0
  fast
)
cosserat_add_runsofa_test(
  Cosserat.Fast.RodScene
  ${COSSERAT_TUTORIAL_ROOT}/getting_started/tutorial_01_discretization_and_visualization.py
  1
  fast
)
cosserat_add_runsofa_test(
  Cosserat.Fast.ShellScene
  ${COSSERAT_SHELL_ROOT}/getting_started/tutorial_01_plate_discretization_and_visualization.py
  1
  fast
)

cosserat_add_runsofa_test(
  Cosserat.Regression.ShellHookeLaw
  ${COSSERAT_TEST_ROOT}/TestShellHookeLawRegression.py
  1
  regression
)
cosserat_add_runsofa_test(
  Cosserat.Regression.UnequalRodMetric
  ${COSSERAT_TEST_ROOT}/TestShellUnequalRodMetric.py
  1
  regression
)
cosserat_add_runsofa_test(
  Cosserat.Regression.CosseratMass
  ${COSSERAT_TEST_ROOT}/TestCosseratMassRecurrence.py
  1
  regression
)
option(COSSERAT_BUILD_LEGACY_CPP_TESTS "Build pre-audit legacy Cosserat C++ tests" OFF)
if(COSSERAT_BUILD_LEGACY_CPP_TESTS)
  add_executable(Cosserat_legacy_tests unit/HookeSeratDiscretMappingTest.cpp)
  target_link_libraries(Cosserat_legacy_tests PRIVATE Cosserat Sofa.Testing)
  target_include_directories(Cosserat_legacy_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)
  add_test(NAME Cosserat.Legacy.Cpp COMMAND Cosserat_legacy_tests)
  set_tests_properties(Cosserat.Legacy.Cpp PROPERTIES LABELS "manual;legacy" TIMEOUT 120)
endif()
