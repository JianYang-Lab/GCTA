# Configure-time reporting: copy compile_commands.json to the source root and
# list every target. Included from the root CMakeLists.txt after the tests
# subdirectory, matching the original statement order.

if(EXISTS "${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json")
    execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json
        ${CMAKE_CURRENT_SOURCE_DIR}/compile_commands.json
    )
endif()

# List all targets: the root directory scope only sees gcta64 and the
# top-level additions, so walk the subdirectories recursively to include the
# module targets defined under src/.
get_property(imported_targets DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" PROPERTY IMPORTED_TARGETS)
foreach(target IN LISTS imported_targets)
    message(STATUS "imported target: ${target}")
endforeach()

function(gcta_list_targets dir)
    get_property(local_targets DIRECTORY ${dir} PROPERTY BUILDSYSTEM_TARGETS)
    foreach(t IN LISTS local_targets)
        message(STATUS "built target: ${t}")
    endforeach()
    get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
    foreach(subdir IN LISTS subdirs)
        gcta_list_targets(${subdir})
    endforeach()
endfunction()

gcta_list_targets("${CMAKE_CURRENT_SOURCE_DIR}")
