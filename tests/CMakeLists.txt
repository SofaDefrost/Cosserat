cmake_minimum_required(VERSION 3.12)
project(Cosserat_tests VERSION 1.0)
find_package(Sofa.Testing REQUIRED)

sofa_find_package(Sofa.SimpleApi REQUIRED)
sofa_find_package(Cosserat REQUIRED)
find_package(liegroups REQUIRED)

set(
    HEADER_FILES
    unit/Example.h
    unit/ClassName.h
    unit/Constraint.h
)

set(SOURCE_FILES
    unit/Strain2FramesCosseratMappingTest.cpp
    unit/LiegroupsIntegrationTest.cpp
    unit/DiscreteCosseratMappingApplyDJTTest.cpp
    unit/LogExpRoundTripTest.cpp
    unit/CosseratNeedleSlidingConstraintTest.cpp
    unit/CosseratSlidingConstraintResolutionTest.cpp
    unit/BeamHookeLawForceFieldRayleighTest.cpp
    unit/CosseratMappingKinematicsTest.cpp
    unit/CosseratFrameSectionTest.cpp
    unit/CosseratFrameLayoutTest.cpp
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
    # Create benchmarks CMakeLists.txt if it doesn't exist
    if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/CMakeLists.txt)
        file(WRITE ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/CMakeLists.txt
"cmake_minimum_required(VERSION 3.12)

project(Cosserat_benchmarks)

set(SOURCE_FILES
    LieGroupBenchmark.cpp
)

add_executable(${PROJECT_NAME} ${SOURCE_FILES})
target_link_libraries(${PROJECT_NAME} Cosserat_SRC)
target_link_libraries(${PROJECT_NAME} benchmark::benchmark_main)

if(APPLE)
    target_link_libraries(${PROJECT_NAME} \"-framework Cocoa\")
endif()
")
    endif()

    add_subdirectory(benchmarks)
endif()