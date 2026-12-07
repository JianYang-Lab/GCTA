# gcta_infra: the platform layer. Everything under src/infra compiles into
# one module; the Logger is its internal hub, so the former per-source
# logger edges collapse. zfstream keeps its zlib link and the Logger keeps
# spdlog; both are stated here because they are not part of the common
# external set applied by gcta_add_module.

gcta_add_module(gcta_infra SOURCES
    file_utils.cpp
    GzipInputStream.cpp
    GzipOutputStream.cpp
    Logger.cpp
    matrix_inverse.cpp
    memory_info.cpp
    numeric_backend.cpp
    random_normal.cpp
    string_utils.cpp
    system_info.cpp
    vector_utils.cpp
    zfstream.cpp)

target_link_libraries(gcta_infra spdlog::spdlog_header_only zstr::zstr zlib)

add_library(gcta::infra ALIAS gcta_infra)
