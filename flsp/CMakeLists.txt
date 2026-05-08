function(flsp_headers)
  target_sources(FleCSI-SP INTERFACE FILE_SET public_headers
    TYPE HEADERS BASE_DIRS ${CMAKE_SOURCE_DIR} FILES ${ARGN})
endfunction()

add_subdirectory(clr)
add_subdirectory(io)
add_subdirectory(util)
