cmake_minimum_required(VERSION 3.12)

project(liegroups_benchmarks)

find_package(benchmark REQUIRED)
find_package(liegroups REQUIRED)
find_package(Eigen3 REQUIRED)

# Set benchmark source files
set(SOURCE_FILES
    LieGroupBenchmark.cpp
)

# Create benchmark executable
add_executable(${PROJECT_NAME} ${SOURCE_FILES})

# Link against required libraries
target_link_libraries(${PROJECT_NAME} PUBLIC
    Eigen3::Eigen
    benchmark::benchmark
    benchmark::benchmark_main
)
target_link_libraries(${PROJECT_NAME} PRIVATE liegroups)

# Add benchmark target
add_custom_target(run_liegroups_benchmarks
    COMMAND ${PROJECT_NAME}
    DEPENDS ${PROJECT_NAME}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Running liegroups benchmarks"
)

