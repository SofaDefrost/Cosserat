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
    unit/CosseratFramesTestUtils.h
)

set(SOURCE_FILES
    unit/Strain2FramesCosseratMappingTest.cpp
    unit/Frames2StrainStrainTypeTest.cpp
    unit/LiegroupsIntegrationTest.cpp
    unit/DiscreteCosseratMappingApplyDJTTest.cpp
    unit/LogExpRoundTripTest.cpp
    unit/CosseratNeedleSlidingConstraintTest.cpp
    unit/CosseratSlidingConstraintResolutionTest.cpp
    unit/Frames2StrainCosseratMappingTest.cpp
    unit/BeamHookeLawForceFieldRayleighTest.cpp
    unit/CosseratMappingKinematicsTest.cpp
    unit/CosseratFrameSectionTest.cpp
    unit/CosseratFrameLayoutTest.cpp
    unit/CosseratFramesForceFieldTest.cpp
    unit/LinearStrainElementForceFieldTest.cpp
)

    add_executable(${PROJECT_NAME} ${HEADER_FILES} ${SOURCE_FILES})
    target_link_libraries(${PROJECT_NAME} Sofa.Testing Sofa.SimpleApi Cosserat liegroups)
    target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)
    # target_link_libraries(${PROJECT_NAME} gtest gtest_main)
    # target_link_libraries(${PROJECT_NAME} SofaGTestMain)

if(APPLE)
    target_link_libraries(${PROJECT_NAME} "-framework Cocoa")
endif()

add_test(NAME ${PROJECT_NAME} COMMAND ${PROJECT_NAME})

# Add integration tests if enabled
if (INTEGRATION_TEST)
    # Set up integration tests
    set(INTEGRATION_SOURCE_FILES
            ../src/liegroups/Tests/integration/LieGroupIntegrationTest.cpp
    )

    add_executable(${PROJECT_NAME}_integration ${INTEGRATION_SOURCE_FILES})
    target_link_libraries(${PROJECT_NAME}_integration Cosserat_SRC)
    target_link_libraries(${PROJECT_NAME}_integration gtest gtest_main)
    target_link_libraries(${PROJECT_NAME}_integration SofaGTestMain)

    if(APPLE)
        target_link_libraries(${PROJECT_NAME}_integration "-framework Cocoa")
    endif()

    add_test(NAME ${PROJECT_NAME}_integration COMMAND ${PROJECT_NAME}_integration)
endif()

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