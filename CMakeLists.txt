cmake_minimum_required(VERSION 3.22)
project(CosseratShell VERSION 21.12.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
include(cmake/Distribution.cmake)
find_package(Sofa.Config 26.06.00 EXACT REQUIRED)
set(COSSERATSHELL_DEPENDENCIES
    Sofa.Component.Constraint.Lagrangian.Model
    Sofa.Component.StateContainer
    Sofa.Component.SolidMechanics.Spring
    Sofa.Component.Mapping.NonLinear
    Sofa.Component.LinearSolver.Iterative
    Sofa.Component.LinearSystem
    Sofa.Component.ODESolver.Backward
    Sofa.GL
    Sofa.Component.Topology.Container.Dynamic)
foreach(dependency IN LISTS COSSERATSHELL_DEPENDENCIES)
    sofa_find_package(${dependency} REQUIRED)
endforeach()
# Cable prestress reuses the native SoftRobots constraint gradient after
# position correction. Declare the dependency rather than copying its API.
sofa_find_package(SoftRobots REQUIRED)
find_package(Threads REQUIRED)
add_library(CosseratShell SHARED)
target_compile_definitions(CosseratShell PRIVATE SOFA_BUILD_COSSERATSHELL)
target_include_directories(CosseratShell PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include/CosseratShell>"
    "$<INSTALL_INTERFACE:include>")
# Keep shell headers and exported symbols independent of the rod plugin.
set(COSSERATSHELL_COMPONENT_SOURCES
    src/CosseratShell/forcefield/standard/CompatibleShellFluidForceField.cpp
    src/CosseratShell/constraint/CableConstraintIntegration.cpp

    src/CosseratShell/forcefield/standard/CompatibleShellForceField.cpp

    src/CosseratShell/mapping/ShellCentroidBodyMapping.cpp
    src/CosseratShell/mapping/CompatibleShellMapping.cpp

    src/CosseratShell/mass/CompatibleShellMassProperties.cpp

    src/CosseratShell/initCosseratShell.cpp
    src/CosseratShell/linearsystem/CompatibleShellMatrixProjection.cpp
    src/CosseratShell/linearsystem/CosseratMatrixLinearSystem.cpp
    src/CosseratShell/solver/CosseratBlockCholeskySolver.cpp
    src/CosseratShell/utils/strain/ShellDenseAlgebra.cpp
    src/CosseratShell/visual/SurfaceForceArrowVisualModel.cpp
)
foreach(source IN LISTS COSSERATSHELL_COMPONENT_SOURCES)
    if(NOT source IN_LIST COSSERATSHELL_build_files)
        message(FATAL_ERROR "Component missing from distribution manifest: ${source}")
    endif()
endforeach()
list(TRANSFORM COSSERATSHELL_COMPONENT_SOURCES PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
target_sources(CosseratShell PRIVATE ${COSSERATSHELL_COMPONENT_SOURCES})
set(HEADER_FILES ${COSSERATSHELL_build_files})
list(FILTER HEADER_FILES INCLUDE REGEX "^src/.*\\.(h|inl|h\\.in)$")
list(TRANSFORM HEADER_FILES PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
target_sources(CosseratShell PRIVATE ${HEADER_FILES})
target_link_libraries(CosseratShell PUBLIC ${COSSERATSHELL_DEPENDENCIES})
target_link_libraries(CosseratShell PRIVATE SoftRobots Threads::Threads)

# Fortran calls use LP64 integers. Default compilation is portable across CPUs.
option(COSSERATSHELL_REQUIRE_LAPACK "Require optimized LP64 BLAS/LAPACK kernels" OFF)
if(DEFINED BLA_SIZEOF_INTEGER AND NOT BLA_SIZEOF_INTEGER STREQUAL "4")
    message(FATAL_ERROR "CosseratShell uses the LP64 BLAS/LAPACK ABI; set BLA_SIZEOF_INTEGER=4")
endif()
set(BLA_SIZEOF_INTEGER 4)
if(COSSERATSHELL_REQUIRE_LAPACK)
    find_package(LAPACK REQUIRED)
else()
    find_package(LAPACK QUIET)
endif()
if(LAPACK_FOUND)
    target_link_libraries(CosseratShell PRIVATE LAPACK::LAPACK)
    target_compile_definitions(CosseratShell PRIVATE COSSERATSHELL_HAS_LAPACK=1)
    if("${LAPACK_LIBRARIES}" MATCHES "openblas")
        target_compile_definitions(CosseratShell PRIVATE COSSERATSHELL_HAS_OPENBLAS=1)
    endif()
    message(STATUS "CosseratShell Shell: LP64 BLAS/LAPACK acceleration enabled")
else()
    message(STATUS "CosseratShell Shell: using portable Eigen dense algebra; timings may differ")
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(CosseratShell PRIVATE -Wall -Wextra -Wpedantic)

endif()
# SOFA 26.06 automatically installs all root *.md/*.txt and Git information.
# Invoke its standard package macro in a clean generated directory so local
# handovers cannot bypass the explicit resource allowlist. No upstream override.
set(COSSERATSHELL_SOURCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")
set(cosseratshell_package_dir "${CMAKE_CURRENT_BINARY_DIR}/distribution")
file(MAKE_DIRECTORY "${cosseratshell_package_dir}")
configure_file(CosseratShellConfig.cmake.in
    "${cosseratshell_package_dir}/CosseratShellConfig.cmake.in" COPYONLY)
file(WRITE "${cosseratshell_package_dir}/CMakeLists.txt"
    "include(\"${COSSERATSHELL_SOURCE_ROOT}/cmake/InstallPackage.cmake\")\n")
add_subdirectory("${cosseratshell_package_dir}" "${cosseratshell_package_dir}/build")
foreach(file IN LISTS COSSERATSHELL_runtime_files)
    get_filename_component(directory "${file}" DIRECTORY)
    install(FILES "${file}" DESTINATION "share/CosseratShell/${directory}")
endforeach()

# Scope compatibility to the dependency target, including when another external
# package declares it later. Never patch SOFA, spdlog or system headers.
include(cmake/SpdlogRangesCompatibility.cmake)
cmake_language(DEFER DIRECTORY "${CMAKE_SOURCE_DIR}" CALL cosseratshell_spdlog_ranges_compatibility)
