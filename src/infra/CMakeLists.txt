# gcta_infra: the platform layer. Everything under src/infra compiles into
# one module; the Logger is its internal hub, so the former per-source
# logger edges collapse. The gzip streams use zstr and the Logger uses spdlog;
# both are stated here because they are not part of the common external set
# applied by gcta_add_module.

# Platform implementations are separate files with one shared interface; the
# source list below selects exactly one implementation of each. The two
# platform axes are selected independently (both resolved in
# cmake/GCTAPlatform.cmake): the operating system picks the memory peak
# counter and the math library the numeric backend binding.
if(GCTA_OS STREQUAL "macos")
    set(gcta_memory_peak_source backends/apple/memory_info.cpp)
else()
    set(gcta_memory_peak_source backends/generic/memory_info.cpp)
endif()

gcta_axis_sources(gcta_numeric_backend_sources "${CMAKE_CURRENT_SOURCE_DIR}" ${GCTA_NUMERIC_BACKEND_SOURCE})

gcta_add_module(gcta_infra SOURCES
    file_utils.cpp
    GzipInputStream.cpp
    GzipOutputStream.cpp
    Logger.cpp
    matrix_inverse.cpp
    memory_info.cpp
    ${gcta_memory_peak_source}
    numeric_backend.cpp
    ${gcta_numeric_backend_sources}
    random_normal.cpp
    string_utils.cpp
    system_info.cpp
    vector_utils.cpp)

target_link_libraries(gcta_infra spdlog::spdlog_header_only zstr::zstr)

add_library(gcta::infra ALIAS gcta_infra)
