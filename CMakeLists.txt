cmake_minimum_required(VERSION 3.22)
project(CosseratShell VERSION 21.12.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
include(cmake/Distribution.cmake)
find_package(Sofa.Config 26.06.00 EXACT REQUIRED)
set(COSSERAT_DEPENDENCIES
    Sofa.Component.Constraint.Lagrangian.Model
    Sofa.Component.StateContainer
    Sofa.Component.SolidMechanics.Spring
    Sofa.Component.Mapping.NonLinear
    Sofa.Component.LinearSolver.Iterative
    Sofa.Component.LinearSystem
    Sofa.Component.ODESolver.Backward
    Sofa.GL
    Sofa.Component.Topology.Container.Dynamic)
foreach(dependency IN LISTS COSSERAT_DEPENDENCIES)
    sofa_find_package(${dependency} REQUIRED)
endforeach()
# Cable prestress reuses the native SoftRobots constraint gradient after
# position correction. Declare the dependency rather than copying its API.
sofa_find_package(SoftRobots REQUIRED)
find_package(Threads REQUIRED)
add_library(CosseratShell SHARED)
target_compile_definitions(CosseratShell PRIVATE SOFA_BUILD_COSSERAT)
target_include_directories(CosseratShell PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include/Cosserat>"
    "$<INSTALL_INTERFACE:include>")
# One native SOFA plugin; existing C++ include namespace is Cosserat.
set(COSSERAT_COMPONENT_SOURCES
    src/Cosserat/forcefield/standard/CompatibleShellFluidForceField.cpp
    src/Cosserat/constraint/CableConstraintIntegration.cpp

    src/Cosserat/forcefield/standard/CompatibleShellForceField.cpp

    src/Cosserat/mapping/ShellCentroidBodyMapping.cpp
    src/Cosserat/mapping/CompatibleShellMapping.cpp

    src/Cosserat/mass/CompatibleShellMassProperties.cpp

    src/Cosserat/initCosserat.cpp
    src/Cosserat/linearsystem/CompatibleShellMatrixProjection.cpp
    src/Cosserat/linearsystem/CosseratMatrixLinearSystem.cpp
    src/Cosserat/solver/CosseratBlockCholeskySolver.cpp
    src/Cosserat/utils/strain/ShellDenseAlgebra.cpp
    src/Cosserat/visual/SurfaceForceArrowVisualModel.cpp
)
foreach(source IN LISTS COSSERAT_COMPONENT_SOURCES)
    if(NOT source IN_LIST COSSERAT_build_files)
        message(FATAL_ERROR "Component missing from distribution manifest: ${source}")
    endif()
endforeach()
list(TRANSFORM COSSERAT_COMPONENT_SOURCES PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
target_sources(CosseratShell PRIVATE ${COSSERAT_COMPONENT_SOURCES})
set(HEADER_FILES ${COSSERAT_build_files})
list(FILTER HEADER_FILES INCLUDE REGEX "^src/.*\\.(h|inl|h\\.in)$")
list(TRANSFORM HEADER_FILES PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
target_sources(CosseratShell PRIVATE ${HEADER_FILES})
target_link_libraries(CosseratShell PUBLIC ${COSSERAT_DEPENDENCIES})
target_link_libraries(CosseratShell PRIVATE SoftRobots Threads::Threads)

# Fortran calls use LP64 integers. Default compilation is portable across CPUs.
option(COSSERAT_REQUIRE_LAPACK "Require optimized LP64 BLAS/LAPACK kernels" OFF)
if(DEFINED BLA_SIZEOF_INTEGER AND NOT BLA_SIZEOF_INTEGER STREQUAL "4")
    message(FATAL_ERROR "CosseratShell uses the LP64 BLAS/LAPACK ABI; set BLA_SIZEOF_INTEGER=4")
endif()
set(BLA_SIZEOF_INTEGER 4)
if(COSSERAT_REQUIRE_LAPACK)
    find_package(LAPACK REQUIRED)
else()
    find_package(LAPACK QUIET)
endif()
if(LAPACK_FOUND)
    target_link_libraries(CosseratShell PRIVATE LAPACK::LAPACK)
    target_compile_definitions(CosseratShell PRIVATE COSSERAT_HAS_LAPACK=1)
    if("${LAPACK_LIBRARIES}" MATCHES "openblas")
        target_compile_definitions(CosseratShell PRIVATE COSSERAT_HAS_OPENBLAS=1)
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
set(COSSERAT_SOURCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")
set(cosserat_package_dir "${CMAKE_CURRENT_BINARY_DIR}/distribution")
file(MAKE_DIRECTORY "${cosserat_package_dir}")
configure_file(CosseratShellConfig.cmake.in
    "${cosserat_package_dir}/CosseratShellConfig.cmake.in" COPYONLY)
file(WRITE "${cosserat_package_dir}/CMakeLists.txt"
    "include(\"${COSSERAT_SOURCE_ROOT}/cmake/InstallPackage.cmake\")\n")
add_subdirectory("${cosserat_package_dir}" "${cosserat_package_dir}/build")
foreach(file IN LISTS COSSERAT_runtime_files)
    get_filename_component(directory "${file}" DIRECTORY)
    install(FILES "${file}" DESTINATION "share/CosseratShell/${directory}")
endforeach()

# Scope compatibility to the dependency target, including when another external
# package declares it later. Never patch SOFA, spdlog or system headers.
include(cmake/SpdlogRangesCompatibility.cmake)
cmake_language(DEFER DIRECTORY "${CMAKE_SOURCE_DIR}" CALL cosserat_spdlog_ranges_compatibility)
