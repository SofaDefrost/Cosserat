cmake_minimum_required(VERSION 3.12)
project(liegroups VERSION 26.12)

find_package(Sofa.Config REQUIRED)
find_package(Eigen3 REQUIRED)

set(HEADER_FILES
  src/liegroups/Types.h
  src/liegroups/LieGroup.h
  src/liegroups/LieGroupIntegrator.h
  src/liegroups/Rn.h
  src/liegroups/SO2.h
  src/liegroups/SE2.h
  src/liegroups/SO3.h
  src/liegroups/SE3.h
  src/liegroups/SE23.h
  src/liegroups/SGal3.h
  src/liegroups/Bundle.h
  src/liegroups/LieGroup.inl
  src/liegroups/SO3.inl
  src/liegroups/SE3.inl
  src/liegroups/SE23.inl
  src/liegroups/SGal3.inl
)

add_library(${PROJECT_NAME} INTERFACE ${HEADER_FILES})
target_link_libraries(${PROJECT_NAME} INTERFACE Eigen3::Eigen)

target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_20)
target_include_directories(${PROJECT_NAME} INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)

include(CMakePackageConfigHelpers)

# Generate package configuration file
configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/liegroupsConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/liegroupsConfig.cmake
    INSTALL_DESTINATION lib/cmake/liegroups
)

# Generate package version file
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/liegroupsConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

# Export the target, required by the packages which link to it publicly
install(TARGETS ${PROJECT_NAME} EXPORT ${PROJECT_NAME}Targets)
export(EXPORT ${PROJECT_NAME}Targets FILE ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Targets.cmake)
install(EXPORT ${PROJECT_NAME}Targets DESTINATION lib/cmake/liegroups)

# Install configuration files
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/liegroupsConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/liegroupsConfigVersion.cmake
    DESTINATION lib/cmake/liegroups
)

install(DIRECTORY src/ DESTINATION include)

add_subdirectory(tests)