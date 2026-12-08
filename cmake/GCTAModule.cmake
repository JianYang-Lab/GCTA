# Shared definition policy for the architecture-owned module libraries and
# the seven legacy per-source targets. Included from the root CMakeLists.txt
# before any module is defined; the functions run in whatever scope calls
# them. Every project module is created through gcta_add_module so warning
# policy, include directories and the common external usage requirements stay
# identical to the former per-source loop, and each target registers itself
# in the GCTA_MODULE_TARGETS global property for the root post-target
# composition (zstd/zlib/GSL includes, Apple behavior, install).

set(COMMON_INCLUDES ${CMAKE_SOURCE_DIR}/include)

# Create one static module library with the project-wide compile interface.
# Intra-project dependencies are NOT passed here: each module file states its
# own target_link_libraries calls so the link graph stays explicit and
# greppable in the file that owns the module.
function(gcta_add_module target)
    cmake_parse_arguments(ARG "" "" "SOURCES" ${ARGN})
    add_library(${target} STATIC ${ARG_SOURCES})
    gcta_enable_project_warnings(${target})

    target_include_directories(${target} PUBLIC
        ${COMMON_INCLUDES}
        ${MKL_INCLUDE}
        # PLINK2.0 pgen library.
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/include"
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/simde")
    # The former per-source targets were defined in the root scope, where
    # CMAKE_INCLUDE_CURRENT_DIR put the source root on the include path for
    # the root-relative third_party includes (Geno.cpp's PgenReader.h).
    # PRIVATE keeps the consumer-visible interface unchanged.
    target_include_directories(${target} PRIVATE ${CMAKE_SOURCE_DIR})

    target_link_libraries(${target}
        Boost::algorithm Boost::math Boost::crc
        Eigen3::Eigen
        Spectra
        sqlite3)

    if(NOT APPLE)
        target_link_libraries(${target} gcta::math_abi)
    endif()

    set_property(GLOBAL APPEND PROPERTY GCTA_MODULE_TARGETS ${target})
endfunction()

# Apply one PRIVATE include directory to a list of targets passed by name.
function(targets_includes targets include_dir)
    foreach(target IN LISTS ${targets})
        target_include_directories(${target} PRIVATE ${include_dir})
    endforeach()
endfunction()
