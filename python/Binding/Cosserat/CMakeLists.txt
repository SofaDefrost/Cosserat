project(Cosserat.Python VERSION 21.12.0)

find_package(liegroups REQUIRED)

set(SOURCE_FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Module_Cosserat.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_PointsManager.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_HookeSeratMapping.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_CosseratIntrinsicState.cpp
)

set(HEADER_FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_PointsManager.h
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_HookeSeratMapping.h
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Binding_CosseratIntrinsicState.h
)

if (NOT TARGET SofaPython3::Plugin)
    find_package(SofaPython3 REQUIRED COMPONENTS Plugin Bindings.Sofa)
endif()
message("t===> " ${SOURCE_FILES}, " <===")
message("t===> " ${HEADER_FILES}, " <===")
SP3_add_python_module(
    TARGET       ${PROJECT_NAME}
    PACKAGE      Cosserat.Python
    MODULE       Cosserat
    DESTINATION  Sofa
    SOURCES      ${SOURCE_FILES}
    HEADERS      ${HEADER_FILES}
    DEPENDS      Cosserat SofaPython3::Plugin SofaPython3::Bindings.Sofa.Core
)

target_link_libraries(${PROJECT_NAME} PRIVATE liegroups)
message("-- SofaPython3 binding for the Cosserat plugin will be created.")
