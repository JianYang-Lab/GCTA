# Module composition: each subdirectory owns the module targets for its
# sources. Included from the root CMakeLists.txt; target definitions and
# their link statements live in the matching module files.

add_subdirectory(infra)
add_subdirectory(linalg)
add_subdirectory(data)
add_subdirectory(cli)
add_subdirectory(analysis)
