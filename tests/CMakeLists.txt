cmake_minimum_required(VERSION 3.12)
project(Cosserat_tests VERSION 1.0)

sofa_find_package(Sofa.Testing REQUIRED)
sofa_find_package(Sofa.SimpleApi REQUIRED)
sofa_find_package(Cosserat REQUIRED)
find_package(liegroups REQUIRED)

# Benchmarks
# Only build benchmarks if Google Benchmark is available
find_package(benchmark QUIET)
if(benchmark_FOUND)
  message(STATUS "Google Benchmark found, enabling benchmark support")
  set(COSSERAT_BUILD_BENCHMARKS ON CACHE BOOL "Compile the benchmarks" FORCE)
else()
  message(STATUS "Google Benchmark not found, benchmarks will be disabled")
  set(COSSERAT_BUILD_BENCHMARKS OFF CACHE BOOL "Compile the benchmarks" FORCE)
endif()

set(
    HEADER_FILES
    unit/Example.h
    unit/ClassName.h
    unit/Constraint.h
)

set(SOURCE_FILES
    unit/Strain2FramesCosseratMappingTest.cpp
    unit/Frames2StrainStrainTypeTest.cpp
    unit/LiegroupsIntegrationTest.cpp
    unit/DiscreteCosseratMappingApplyDJTTest.cpp
    unit/LogExpRoundTripTest.cpp
    unit/CosseratNeedleSlidingConstraintTest.cpp
    unit/CosseratSlidingConstraintResolutionTest.cpp
    unit/BeamHookeLawForceFieldRayleighTest.cpp
    unit/CosseratMappingKinematicsTest.cpp
    unit/CosseratFrameSectionTest.cpp
    unit/CosseratFrameLayoutTest.cpp

    integration/LieGroupAdvancedFeaturesTest.cpp
    integration/MultiSectionBeamTest.cpp
)

    add_executable(${PROJECT_NAME} ${HEADER_FILES} ${SOURCE_FILES})
    target_link_libraries(${PROJECT_NAME} Sofa.Testing Sofa.SimpleApi Cosserat liegroups)
    target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)

if(APPLE)
    target_link_libraries(${PROJECT_NAME} "-framework Cocoa")
endif()

add_test(NAME ${PROJECT_NAME} COMMAND ${PROJECT_NAME})

# Cosserat-specific liegroups tests are kept separate from the generic liegroups target.
set(COSSERAT_LIEGROUPS_TEST_FILES
    unit/CosseratSE3IntegratorTest.cpp
    unit/CosseratSE3IntegratorOrderTest.cpp
    unit/CosseratComponentOrderTest.cpp
    unit/CosseratBodyJacobianUncertaintyTest.cpp
    unit/test_HookeSerat_Phase1.cpp
    unit/test_HookeSerat_Comprehensive.cpp
    unit/test_Phase2.cpp
    unit/test_jacobian_verification.cpp
)
add_executable(CosseratLiegroupsTests ${COSSERAT_LIEGROUPS_TEST_FILES})
target_link_libraries(CosseratLiegroupsTests Sofa.Testing Sofa.SimpleApi Cosserat liegroups)
target_include_directories(CosseratLiegroupsTests PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../src
    ${CMAKE_CURRENT_SOURCE_DIR}/../extlibs/liegroups/tests/unit
)
add_test(NAME CosseratLiegroupsTests COMMAND CosseratLiegroupsTests)

# Add Python binding tests if Python is available
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/unit/test_cosserat_bindings.py")
    # Add Python test
    add_test(
        NAME CosseratPythonBindings
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit/test_cosserat_bindings.py
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    )

    # Set environment for Python tests
    set_tests_properties(CosseratPythonBindings PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/lib/python3/site-packages:$ENV{PYTHONPATH}"
    )

    message(STATUS "Added Python binding tests")
else()
    message(STATUS "Python interpreter not found or test file missing - Python tests disabled")
endif()

# Add benchmarks subdirectory if benchmarks are enabled
if(COSSERAT_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()