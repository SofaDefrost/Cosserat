cmake_minimum_required(VERSION 3.12)

project(Cosserat_benchmarks)

find_package(Cosserat)
find_package(liegroups)

set(SOURCE_FILES
    benchmark_HookeSerat.cpp
)

add_executable(${PROJECT_NAME} ${SOURCE_FILES})
target_link_libraries(${PROJECT_NAME} PRIVATE liegroups)
target_link_libraries(${PROJECT_NAME} PUBLIC Cosserat)
target_link_libraries(${PROJECT_NAME} PUBLIC benchmark::benchmark_main)

if(APPLE)
    target_link_libraries(${PROJECT_NAME} PRIVATE "-framework Cocoa")
endif()
