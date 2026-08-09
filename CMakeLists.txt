cmake_minimum_required(VERSION 3.12)
project(Cosserat VERSION 21.12.0)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(cmake/environment.cmake)

find_package(Sofa.Config REQUIRED)
sofa_find_package(Sofa.Component.Constraint.Lagrangian.Model REQUIRED)
sofa_find_package(Sofa.Component.StateContainer REQUIRED)
sofa_find_package(Sofa.Component.Mapping.NonLinear REQUIRED)
sofa_find_package(Sofa.Component.LinearSystem REQUIRED)
sofa_find_package(Sofa.GL REQUIRED)
sofa_find_package(Sofa.Component.Topology.Container.Dynamic REQUIRED)

sofa_find_package(STLIB QUIET)

if(STLIB_FOUND)
    message("-- Found dependency : 'STLIB' plugin .")
else()
    message("-- The highly recommended 'STLIB' plugin is missing. You can compile Cosserat but some of the provided python examples will not work. ")
endif()

set(SRC_ROOT_DIR src/${PROJECT_NAME})
set(SRC_ROOT_LIE_GROUPE src/liegroups)
# set(SRC_TEST_UNIT tests/unit)

set(HEADER_FILES
  # Lie group implementations
  ${SRC_ROOT_LIE_GROUPE}/Types.h
  ${SRC_ROOT_LIE_GROUPE}/LieGroupBase.h
  ${SRC_ROOT_LIE_GROUPE}/RealSpace.h
  ${SRC_ROOT_LIE_GROUPE}/SO2.h
  ${SRC_ROOT_LIE_GROUPE}/SE2.h
  ${SRC_ROOT_LIE_GROUPE}/SO3.h
  ${SRC_ROOT_LIE_GROUPE}/SE3.h
  ${SRC_ROOT_LIE_GROUPE}/SE23.h
  ${SRC_ROOT_LIE_GROUPE}/SGal3.h
  ${SRC_ROOT_LIE_GROUPE}/Bundle.h
  ${SRC_ROOT_LIE_GROUPE}/LieGroupBase.inl
  ${SRC_ROOT_LIE_GROUPE}/SO3.inl
  ${SRC_ROOT_LIE_GROUPE}/SE3.inl
  ${SRC_ROOT_LIE_GROUPE}/SE23.inl
  ${SRC_ROOT_LIE_GROUPE}/SGal3.inl

  ${SRC_ROOT_DIR}/config.h.in
  ${SRC_ROOT_DIR}/fwd.h
  ${SRC_ROOT_DIR}/types.h
  ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.h
  ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.inl
  ${SRC_ROOT_DIR}/mapping/Strain2RigidCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/Strain2RigidCosseratMapping.inl
  ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.inl
  ${SRC_ROOT_DIR}/utils/ShellKinematics.h
  ${SRC_ROOT_DIR}/utils/ShellAssemblyCommon.h
  ${SRC_ROOT_DIR}/mapping/StrainAssemblyMapping.h
  ${SRC_ROOT_DIR}/mapping/StrainAssemblyMapping.inl
  ${SRC_ROOT_DIR}/mapping/RodCenterlineMapping.h
  ${SRC_ROOT_DIR}/mapping/RodCenterlineMapping.inl
  ${SRC_ROOT_DIR}/mapping/ShellGaussPointMapping.h
  ${SRC_ROOT_DIR}/mapping/ShellGaussPointMapping.inl
  ${SRC_ROOT_DIR}/mapping/ShellFrameMapping.h
  ${SRC_ROOT_DIR}/mapping/ShellFrameMapping.inl
  ${SRC_ROOT_DIR}/linearsystem/CosseratMatrixLinearSystem.h
  ${SRC_ROOT_DIR}/mapping/BaseCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/BaseCosseratMapping.inl
  ${SRC_ROOT_DIR}/mapping/DiscreteCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/DiscreteCosseratMapping.inl
  # ${SRC_ROOT_DIR}/mapping/DiscreteDynamicCosseratMapping.h
  # ${SRC_ROOT_DIR}/mapping/DiscreteDynamicCosseratMapping.inl
  ${SRC_ROOT_DIR}/engine/ProjectionEngine.h
  ${SRC_ROOT_DIR}/engine/ProjectionEngine.inl
  ${SRC_ROOT_DIR}/mapping/DifferenceMultiMapping.h
  ${SRC_ROOT_DIR}/mapping/DifferenceMultiMapping.inl
  ${SRC_ROOT_DIR}/mapping/RigidDistanceMapping.h
  ${SRC_ROOT_DIR}/mapping/RigidDistanceMapping.inl
  ${SRC_ROOT_DIR}/engine/PointsManager.h
  ${SRC_ROOT_DIR}/engine/PointsManager.inl
  ${SRC_ROOT_DIR}/forcefield/standard/BaseBeamForceField.h
  ${SRC_ROOT_DIR}/forcefield/standard/BaseBeamForceField.inl
  ${SRC_ROOT_DIR}/forcefield/standard/BeamHookeLawForceField.h
  ${SRC_ROOT_DIR}/forcefield/standard/BeamHookeLawForceField.inl
  ${SRC_ROOT_DIR}/forcefield/rigid/BeamHookeLawForceFieldRigid.h
  ${SRC_ROOT_DIR}/forcefield/rigid/BeamHookeLawForceFieldRigid.inl
  ${SRC_ROOT_DIR}/forcefield/base/HookeSeratBaseForceField.h
  ${SRC_ROOT_DIR}/forcefield/base/HookeSeratBaseForceField.inl
  ${SRC_ROOT_DIR}/forcefield/standard/HookeSeratPCSForceField.h
  ${SRC_ROOT_DIR}/forcefield/standard/HookeSeratPCSForceField.inl
  ${SRC_ROOT_DIR}/forcefield/standard/ShellHookeLawForceField.h
	${SRC_ROOT_DIR}/forcefield/standard/ShellFrameGravityForceField.h
  ${SRC_ROOT_DIR}/forcefield/standard/ShellPointWrenchForceField.h
  ${SRC_ROOT_DIR}/mass/CosseratMass.h
  # ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.h
  # ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.inl
  ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.h
  ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.inl
  ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.h
  ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.inl
  ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.h
  ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.inl
)
set(SOURCE_FILES
    ${SRC_ROOT_DIR}/initCosserat.cpp
    ${SRC_ROOT_DIR}/mapping/BaseCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.cpp
    ${SRC_ROOT_DIR}/mapping/Strain2RigidCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/StrainAssemblyMapping.cpp
    ${SRC_ROOT_DIR}/mapping/RodCenterlineMapping.cpp
    ${SRC_ROOT_DIR}/mapping/ShellGaussPointMapping.cpp
    ${SRC_ROOT_DIR}/mapping/ShellFrameMapping.cpp
    ${SRC_ROOT_DIR}/linearsystem/CosseratMatrixLinearSystem.cpp

    ${SRC_ROOT_DIR}/mapping/DiscreteCosseratMapping.cpp
    # ${SRC_ROOT_DIR}/mapping/DiscreteDynamicCosseratMapping.cpp
    ${SRC_ROOT_DIR}/engine/ProjectionEngine.cpp
    ${SRC_ROOT_DIR}/mapping/DifferenceMultiMapping.cpp
    ${SRC_ROOT_DIR}/mapping/RigidDistanceMapping.cpp
    ${SRC_ROOT_DIR}/engine/PointsManager.cpp
    ${SRC_ROOT_DIR}/forcefield/standard/BaseBeamForceField.cpp
    ${SRC_ROOT_DIR}/forcefield/standard/BeamHookeLawForceField.cpp
    ${SRC_ROOT_DIR}/forcefield/base/HookeSeratBaseForceField.cpp
    ${SRC_ROOT_DIR}/forcefield/rigid/BeamHookeLawForceFieldRigid.cpp
    ${SRC_ROOT_DIR}/forcefield/standard/HookeSeratPCSForceField.cpp
    ${SRC_ROOT_DIR}/forcefield/standard/ShellHookeLawForceField.cpp
	${SRC_ROOT_DIR}/forcefield/standard/ShellFrameGravityForceField.cpp
    ${SRC_ROOT_DIR}/forcefield/standard/ShellPointWrenchForceField.cpp
    ${SRC_ROOT_DIR}/mass/CosseratMass.cpp
    ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.cpp
    ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.cpp
    ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.cpp
    ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.cpp
)

sofa_find_package(SoftRobots QUIET)
if(SoftRobots_FOUND)
  message("-- Found dependency : 'SoftRobots' plugin .")

  set(COSSERAT_USES_SOFTROBOTS ON)
  list(APPEND HEADER_FILES
        ${SRC_ROOT_DIR}/constraint/CosseratActuatorConstraint.h
        ${SRC_ROOT_DIR}/constraint/CosseratActuatorConstraint.inl

        ${SRC_ROOT_DIR}/constraint/QPSlidingConstraint.h
        ${SRC_ROOT_DIR}/constraint/QPSlidingConstraint.inl
  )
  list(APPEND SOURCE_FILES
        ${SRC_ROOT_DIR}/constraint/CosseratActuatorConstraint.cpp

        ${SRC_ROOT_DIR}/constraint/QPSlidingConstraint.cpp
  )
else()
  message("-- SoftRobots dependency has not been found, some features like QPSlidingConstraint and CosseratActuatorConstraint will not be available. ")
endif()


file(GLOB_RECURSE RESOURCE_FILES  "*.md" "*.psl" "*.py" "*.pyscn" "*.py3scn" "*.scn" "*.ah")


if(WIN32)
  add_definitions(-D_WINSOCKAPI_)
endif()


add_library(${PROJECT_NAME} SHARED ${HEADER_FILES} ${SOURCE_FILES} ${DOC_FILES} )
target_link_libraries(${PROJECT_NAME}
    Sofa.Component.Constraint.Lagrangian.Model
    Sofa.Component.StateContainer
    Sofa.Component.Mapping.NonLinear
    Sofa.Component.LinearSystem
    Sofa.GL
    Sofa.Component.Topology.Container.Dynamic
)

# Tight Inclusion expects a wrapper introduced by newer spdlog releases. Keep
# the system spdlog used by ROS 2 and provide only the missing forwarding header.
if(TARGET tight_inclusion)
  target_include_directories(tight_inclusion PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compat"
  )
endif()

option(COSSERAT_ENABLE_STRICT_WARNINGS "Enable additional compiler warnings for Cosserat" ON)
if(COSSERAT_ENABLE_STRICT_WARNINGS)
  if(MSVC)
    target_compile_options(${PROJECT_NAME} PRIVATE /W4)
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${PROJECT_NAME} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endif()

set(COSSERAT_CLANG_FORMAT_FILES
  ${CMAKE_CURRENT_SOURCE_DIR}/tests/fast/ShellFrameMappingConsistencyTest.cpp
)
find_program(COSSERAT_CLANG_FORMAT_EXECUTABLE NAMES clang-format)
if(COSSERAT_CLANG_FORMAT_EXECUTABLE)
  add_custom_target(Cosserat_format
    COMMAND ${COSSERAT_CLANG_FORMAT_EXECUTABLE} -i ${COSSERAT_CLANG_FORMAT_FILES}
    COMMENT "Formatting audited Cosserat C++ sources"
    VERBATIM
  )
  add_custom_target(Cosserat_format_check
    COMMAND ${CMAKE_COMMAND}
      -DCLANG_FORMAT_EXECUTABLE=${COSSERAT_CLANG_FORMAT_EXECUTABLE}
      "-DFORMAT_FILES=${COSSERAT_CLANG_FORMAT_FILES}"
      -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_clang_format.cmake
    COMMENT "Checking audited Cosserat C++ source formatting"
    VERBATIM
  )
else()
  message(STATUS "clang-format not found; Cosserat format targets are unavailable")
endif()


if(SoftRobots_FOUND)
  target_link_libraries(${PROJECT_NAME} SoftRobots)
endif()

find_package(SofaPython3 REQUIRED)
if (SofaPython3_FOUND)
  add_subdirectory(python/Binding)
endif()

## Install rules for the library and headers; CMake package configurations files
sofa_create_package_with_targets(
    PACKAGE_NAME ${PROJECT_NAME}
    PACKAGE_VERSION ${PROJECT_VERSION}
    TARGETS ${PROJECT_NAME} AUTO_SET_TARGET_PROPERTIES
    INCLUDE_SOURCE_DIR "src"
    INCLUDE_INSTALL_DIR ${PROJECT_NAME}
    EXAMPLE_INSTALL_DIR "tutorials"
    RELOCATABLE "plugins"
)


# Tests
set(_cosserat_build_tests_default ON)
if(DEFINED SOFA_BUILD_TESTS AND NOT SOFA_BUILD_TESTS)
  set(_cosserat_build_tests_default OFF)
endif()
option(COSSERAT_BUILD_TESTS "Build the fast and regression Cosserat tests" ${_cosserat_build_tests_default})
option(COSSERAT_BUILD_EXTENDED_TESTS "Build legacy and research-oriented Cosserat tests" OFF)
if(COSSERAT_BUILD_TESTS)
  message(STATUS "Building Cosserat tests")
  enable_testing()
  add_subdirectory(tests)
  add_custom_target(Cosserat_fast_tests
    COMMAND ${CMAKE_CTEST_COMMAND}
      --test-dir ${CMAKE_CURRENT_BINARY_DIR}/tests
      --label-regex fast
      --output-on-failure
    DEPENDS Cosserat_fast_cpp_tests
    USES_TERMINAL
  )
  add_custom_target(Cosserat_regression_tests
    COMMAND ${CMAKE_CTEST_COMMAND}
      --test-dir ${CMAKE_CURRENT_BINARY_DIR}/tests
      --label-regex regression
      --output-on-failure
    DEPENDS Cosserat
    USES_TERMINAL
  )
  if(TARGET runSofa)
    add_dependencies(Cosserat_fast_tests runSofa)
    add_dependencies(Cosserat_regression_tests runSofa)
  endif()
  if(COSSERAT_BUILD_EXTENDED_TESTS)
    add_subdirectory(src/liegroups/Tests)
  endif()
else()
  message(STATUS "Cosserat tests are disabled (enable with -DCOSSERAT_BUILD_TESTS=ON)")
endif()

# Benchmarks
# Only build benchmarks if Google Benchmark is available
find_package(benchmark QUIET)
if(benchmark_FOUND)
  message(STATUS "Google Benchmark found, enabling benchmark support")
  cmake_dependent_option(COSSERAT_BUILD_BENCHMARKS "Compile the benchmarks" ON "COSSERAT_BUILD_TESTS" OFF)
else()
  message(STATUS "Google Benchmark not found, benchmarks will be disabled")
  set(COSSERAT_BUILD_BENCHMARKS OFF CACHE BOOL "Compile the benchmarks" FORCE)
endif()

# Examples
option(COSSERAT_BUILD_EXAMPLES "Build Cosserat examples" OFF)

# Autodiff support (optional)
option(COSSERAT_WITH_AUTODIFF "Enable automatic differentiation support" OFF)
if(COSSERAT_WITH_AUTODIFF)
  find_package(autodiff QUIET HINTS "${CMAKE_CURRENT_SOURCE_DIR}/../autodiff")
  if(autodiff_FOUND)
    message(STATUS "autodiff library found, enabling autodiff support")
    target_link_libraries(${PROJECT_NAME} autodiff::autodiff)
    target_compile_definitions(${PROJECT_NAME} PUBLIC COSSERAT_WITH_AUTODIFF)
  else()
    message(WARNING "COSSERAT_WITH_AUTODIFF is ON but autodiff library not found")
  endif()
endif()
if(COSSERAT_BUILD_EXAMPLES)
  message(STATUS "Building Cosserat examples")
  add_subdirectory(examples)
else()
  message(STATUS "Cosserat examples will be disabled (enable with -DCOSSERAT_BUILD_EXAMPLES=ON)")
endif()


# Config files and install rules for pythons scripts
sofa_install_pythonscripts(PLUGIN_NAME ${PROJECT_NAME} PYTHONSCRIPTS_SOURCE_DIR "examples/python3/")

include(cmake/packaging.cmake)
