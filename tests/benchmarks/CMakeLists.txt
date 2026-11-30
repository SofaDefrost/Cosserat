cmake_minimum_required(VERSION 3.12)

project(Cosserat_benchmarks)

set(SOURCE_FILES
    LieGroupBenchmark.cpp
)

add_executable(${PROJECT_NAME} ${SOURCE_FILES})
target_link_libraries(${PROJECT_NAME} Cosserat_SRC)
target_link_libraries(${PROJECT_NAME} benchmark::benchmark_main)

if(APPLE)
    target_link_libraries(Cosserat_tests "-framework Cocoa")
endif()
