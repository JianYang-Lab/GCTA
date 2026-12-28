# gcta_infra: the platform layer. Everything under src/infra compiles into
# one module; the Logger is its internal hub, so the former per-source
# logger edges collapse. The gzip streams use zstr and the Logger uses spdlog;
# both are stated here because they are not part of the common external set
# applied by gcta_add_module.

# Platform implementations are separate files with one shared interface; the
# source list below selects exactly one implementation of each. The two
# platform axes are selected independently (both are resolved in
# cmake/GCTAPlatform.cmake): the operating system picks the files under
# os/<os>/ and the math library the numeric backend binding and the symmetric
# eigendecomposition. The OpenBLAS runtime override needs both axes and is the
# one entry the combination table decides for them together. The arch/ files
# hold CPU ISA-specific kernels behind macro-free infra interfaces: CMake
# compiles them into gcta_infra and each target slice selects its ISA variant
# through infra/architecture.h, so cross and universal builds need no host test.
gcta_axis_sources(gcta_os_sources "${CMAKE_CURRENT_SOURCE_DIR}"
    os/${GCTA_OS}/aligned_memory.cpp
    os/${GCTA_OS}/environment.cpp
    os/${GCTA_OS}/file_utils.cpp
    os/${GCTA_OS}/memory_info.cpp
    os/${GCTA_OS}/number_parsing.cpp
    os/${GCTA_OS}/system_info.cpp
    os/${GCTA_OS}/terminal.cpp)
gcta_axis_sources(gcta_backend_sources "${CMAKE_CURRENT_SOURCE_DIR}"
    ${GCTA_NUMERIC_BACKEND_SOURCE}
    ${GCTA_SYMMETRIC_EIGEN_SOURCE}
    ${GCTA_DENSE_INVERT_SOURCE}
    ${GCTA_SPARSE_SOLVER_SOURCE}
    ${GCTA_RUNTIME_OVERRIDE_SOURCE})

gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}"
    arch/bed_decode.cpp
    arch/bit_ops.cpp
    arch/geno_word_counts.cpp
    arch/mask_counts.cpp
    arch/popcount.cpp
    arch/simd_label.cpp)

gcta_add_module(gcta_infra SOURCES
    ${gcta_arch_sources}
    file_utils.cpp
    GzipInputStream.cpp
    GzipOutputStream.cpp
    Logger.cpp
    matrix_inverse.cpp
    memory_info.cpp
    numeric_backend.cpp
    ${gcta_backend_sources}
    ${gcta_os_sources}
    random_normal.cpp
    string_utils.cpp
    system_info.cpp
    vector_utils.cpp)

target_link_libraries(gcta_infra spdlog::spdlog_header_only zstr::zstr)

add_library(gcta::infra ALIAS gcta_infra)
