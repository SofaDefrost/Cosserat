cmake_minimum_required(VERSION 3.12)
project(Cosserat VERSION 21.12.0)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(cmake/environment.cmake)

find_package(Sofa.Config REQUIRED)
sofa_find_package(Sofa.Component.Constraint.Lagrangian.Model REQUIRED)
sofa_find_package(Sofa.Component.StateContainer REQUIRED)
sofa_find_package(Sofa.Component.Mapping.NonLinear REQUIRED)
sofa_find_package(Sofa.GL QUIET)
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
  ${SRC_ROOT_DIR}/mapping/CosseratBeamGeometry.h
  ${SRC_ROOT_DIR}/mapping/CosseratBeamGeometry.inl
  ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.h
  ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.inl
  ${SRC_ROOT_DIR}/mapping/Strain2FramesCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/Strain2FramesCosseratMapping.inl
  ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.inl
  ${SRC_ROOT_DIR}/mapping/LinearStrainElementMapping.h
  ${SRC_ROOT_DIR}/mapping/LinearStrainElementMapping.inl
  ${SRC_ROOT_DIR}/mapping/TwoNodeElement.h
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
  # ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.h
  # ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.inl
  ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.h
  ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.inl
  ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.h
  ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.inl
  ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.h
  ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.inl
  # Lie-group controllers
  ${SRC_ROOT_DIR}/controller/CosseratILQRController.h
  ${SRC_ROOT_DIR}/controller/CosseratILQRController.inl
  # Painless / Staggered Cosserat
  ${SRC_ROOT_DIR}/engine/CosseratBeamGeometryEngine.h
  ${SRC_ROOT_DIR}/engine/CosseratTopologyBuilder.h
  ${SRC_ROOT_DIR}/engine/CosseratIntrinsicState.h
  ${SRC_ROOT_DIR}/engine/PainlessBeamForceField.h
  ${SRC_ROOT_DIR}/mapping/StaggeredCosseratMapping.h
  ${SRC_ROOT_DIR}/mapping/KinematicChainMapping.h
  ${SRC_ROOT_DIR}/mapping/KinematicChainMapping.inl
)
set(SOURCE_FILES
    ${SRC_ROOT_DIR}/initCosserat.cpp
    ${SRC_ROOT_DIR}/mapping/BaseCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/CosseratGeometryMapping.cpp
    ${SRC_ROOT_DIR}/mapping/Strain2FramesCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/Frames2StrainCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/LinearStrainElementMapping.cpp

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
    ${SRC_ROOT_DIR}/forcefield/experimental/CosseratInternalActuation.cpp
    ${SRC_ROOT_DIR}/constraint/CosseratSlidingConstraint.cpp
    ${SRC_ROOT_DIR}/mapping/LegendrePolynomialsMapping.cpp
    ${SRC_ROOT_DIR}/constraint/CosseratNeedleSlidingConstraint.cpp
    # Lie-group controllers
    ${SRC_ROOT_DIR}/controller/CosseratILQRController.cpp
    # Painless / Staggered Cosserat
    ${SRC_ROOT_DIR}/engine/CosseratBeamGeometryEngine.cpp
    ${SRC_ROOT_DIR}/engine/CosseratTopologyBuilder.cpp
    ${SRC_ROOT_DIR}/engine/CosseratIntrinsicState.cpp
    ${SRC_ROOT_DIR}/engine/PainlessBeamForceField.cpp
    ${SRC_ROOT_DIR}/mapping/StaggeredCosseratMapping.cpp
    ${SRC_ROOT_DIR}/mapping/KinematicChainMapping.cpp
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
    Sofa.GL
    Sofa.Component.Topology.Container.Dynamic
)


if(Sofa.GL_FOUND)
  target_link_libraries(${PROJECT_NAME} Sofa.GL)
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
# If SOFA_BUILD_TESTS exists and is OFF, then these tests will be auto-disabled

cmake_dependent_option(COSSERAT_BUILD_TESTS "Compile the tests" ON "SOFA_BUILD_TESTS OR NOT DEFINED SOFA_BUILD_TESTS" OFF)
if(COSSERAT_BUILD_TESTS)
  message(STATUS "Building Cosserat tests")
  enable_testing()

  # Tests for liegroups are in their own directory
  add_subdirectory(src/liegroups/Tests)
  add_subdirectory(tests)

else()
  message(STATUS "Cosserat tests will be disabled")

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
