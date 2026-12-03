cmake_minimum_required(VERSION 3.12)

project(liegroups_tests VERSION 26.12)

find_package(liegroups REQUIRED)
find_package(Sofa.Testing REQUIRED)
sofa_find_package(Sofa.SimpleApi REQUIRED)

# Benchmarks
# Only build benchmarks if Google Benchmark is available
find_package(benchmark QUIET)
if(benchmark_FOUND)
  message(STATUS "Google Benchmark found, enabling benchmark for liegroups target")
  set(LIEGROUPS_BUILD_BENCHMARKS ON CACHE BOOL "Compile the benchmarks" FORCE)
else()
  message(STATUS "Google Benchmark not found, benchmarks will be disabled for liegroups target")
  set(LIEGROUPS_BUILD_BENCHMARKS OFF CACHE BOOL "Compile the benchmarks" FORCE)
endif()

# Add test sources
set(LIEGROUPS_TEST_FILES
        integration/SO2Test.cpp
        integration/UtilsTest.cpp
        integration/LieGroupTest.cpp
        integration/TypesTest.cpp
        integration/RnTest.cpp
        integration/SE2Test.cpp
        integration/SE23Test.cpp
        integration/SGal3Test.cpp
        integration/SE3Test.cpp
        integration/SO3Test.cpp
        integration/LieGroupIntegrationTest.cpp
    
        # Unit tests
        unit/test_jacobian_verification.cpp
        unit/test_SO3_Jacobians.cpp
        unit/test_LieGroup_Instantiation.cpp
        unit/test_LieGroup_Generic.cpp
        unit/test_SE3_Numerics.cpp
        unit/test_SE2_Audit.cpp
        unit/test_SE23_Audit.cpp
        unit/test_SGal3_Audit.cpp
        unit/test_Bundle_Audit.cpp
        unit/test_Types_Numerics.cpp
        unit/test_SO3_SE3_Audit.cpp
        unit/test_HookeSerat_Phase1.cpp
        unit/test_Phase2.cpp
        unit/test_HookeSerat_Comprehensive.cpp
        unit/test_MultiSectionBeam.cpp
        unit/test_AdvancedFeatures.cpp
        unit/test_TwistWrench.cpp
        unit/test_RevoluteJoint.cpp
        unit/test_MultiDofJoints.cpp
        unit/test_ComponentOrder.cpp
        unit/test_LieGroupIntegrators.cpp
        unit/test_BodyJacobianUncertaintyBezier.cpp
        unit/test_LinearStrainElement.cpp
        unit/test_LinearStrainElementCantilever.cpp

        # Differentiation tests
        differentiation/test_finite_differences.cpp
        differentiation/test_analytical_jacobians.cpp
        differentiation/test_trajectory_optimization.cpp
        
        # Control tests
        control/test_ilqr_control.cpp
        
        # Calibration tests
        calibration/test_parameter_estimation.cpp
)

# Add autodiff test if enabled
if(COSSERAT_WITH_AUTODIFF)
    list(APPEND LIEGROUPS_TEST_FILES
        differentiation/test_autodiff_integration.cpp
    )
endif()

# If unit tests are enabled
message("=======> Buildin lieGroup test", ${UNIT_TEST})

    # Create test executable
    message("=======> Buildin lieGroup test" )
    add_executable(${PROJECT_NAME} ${LIEGROUPS_TEST_FILES})
    # Link against required libraries
    target_link_libraries(${PROJECT_NAME} PUBLIC
        Sofa.Testing
        Cosserat
        Sofa.SimpleApi)

    target_link_libraries(${PROJECT_NAME} PRIVATE liegroups)

    # Include directories
    target_include_directories(${PROJECT_NAME} PRIVATE
        ${CMAKE_SOURCE_DIR}/src
    )
    add_definitions("-DCOSSETRAT_TEST_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}/\"")

    # Add test
    add_test(NAME ${PROJECT_NAME} COMMAND ${PROJECT_NAME})


# Add benchmarks subdirectory if benchmarks are enabled
if(LIEGROUPS_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

