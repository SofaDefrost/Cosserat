add_subdirectory(Cosserat)
# The Lie group binding lives with its library in extlibs/liegroups since fe2e108.
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../extlibs/liegroups/python/LieGroups ${CMAKE_CURRENT_BINARY_DIR}/LieGroups)
