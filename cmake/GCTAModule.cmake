# Shared definition policy for the architecture-owned module libraries and
# the six legacy per-source targets. Included from the root CMakeLists.txt
# before any module is defined; the functions run in whatever scope calls
# them. Every project module is created through gcta_add_module so warning
# policy, the common include directories and OpenMP are applied consistently,
# and each target registers itself in the GCTA_MODULE_TARGETS global property
# for the root post-target composition (zstd/zlib/GSL includes). External
# dependencies that only one module uses are linked by that module's own
# CMakeLists.txt.

# The common include directories: the project headers and the headers CMake
# generates, such as the backend forwarding header infra/backend_selection.h.
set(COMMON_INCLUDES ${PROJECT_SOURCE_DIR}/include ${GCTA_GENERATED_INCLUDE_DIR})

# Create one static module library with the project-wide compile interface.
# Intra-project dependencies are NOT passed here: each module file states its
# own target_link_libraries calls so the link graph stays explicit and
# greppable in the file that owns the module. The math backend's definitions,
# headers and library arrive through gcta::math_abi; OpenMP's flags and
# runtime arrive through OpenMP::OpenMP_CXX.
function(gcta_add_module target)
    cmake_parse_arguments(ARG "" "" "SOURCES" ${ARGN})
    add_library(${target} STATIC ${ARG_SOURCES})
    gcta_enable_project_warnings(${target})

    target_include_directories(${target} PUBLIC ${COMMON_INCLUDES})

    target_link_libraries(${target}
        Boost::algorithm Boost::math
        Eigen3::Eigen
        gcta::math_abi
        OpenMP::OpenMP_CXX)

    set_property(GLOBAL APPEND PROPERTY GCTA_MODULE_TARGETS ${target})
endfunction()

# Apply one PRIVATE include directory to a list of targets passed by name.
function(targets_includes targets include_dir)
    foreach(target IN LISTS ${targets})
        target_include_directories(${target} PRIVATE ${include_dir})
    endforeach()
endfunction()
