# Third-party dependencies via CPM. Included from the root CMakeLists.txt
# after GCTAOptions.cmake; each package pins its version and build options.

# Dependency projects share BUILD_TESTING; keep their test suites disabled.
set(BUILD_TESTING OFF CACHE BOOL "Build dependency tests" FORCE)

# Fetch 3rd parties
include(cmake/CPM.cmake)
set(FETCHCONTENT_QUIET OFF)

CPMAddPackage(
    NAME zlib
    GITHUB_REPOSITORY madler/zlib
    GIT_TAG v1.3.1
    DOWNLOAD_ONLY YES)

# The legacy reference binary resolves libz from the host at run time, and
# deflate output differs between zlib implementations even at the same level.
# Link the host library on Unix so gzip artifacts stay byte-identical to the
# reference; use the fetched zlib, with its bundled DLL, on Windows.
if(WIN32)
    set(ZLIB_BUILD_EXAMPLES OFF CACHE BOOL "Build zlib examples" FORCE)
    file(MAKE_DIRECTORY ${zlib_BINARY_DIR})
    add_subdirectory(${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})
else()
    include(CheckIncludeFile)
    check_include_file(unistd.h Z_HAVE_UNISTD_H)
    file(MAKE_DIRECTORY ${zlib_BINARY_DIR})
    configure_file(${zlib_SOURCE_DIR}/zconf.h.cmakein ${zlib_BINARY_DIR}/zconf.h @ONLY)
    find_library(GCTA_ZLIB_RUNTIME NAMES z libz.so.1)
    if(NOT GCTA_ZLIB_RUNTIME)
        message(FATAL_ERROR "zlib runtime library not found")
    endif()
    add_library(zlib INTERFACE)
    target_include_directories(zlib INTERFACE ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})
    target_link_libraries(zlib INTERFACE ${GCTA_ZLIB_RUNTIME})
endif()

# zstr is header-only; keep it on the project's zlib target instead of
# letting its upstream CMake find a different runtime.
CPMAddPackage(
    NAME zstr
    GITHUB_REPOSITORY mateidavid/zstr
    GIT_TAG v1.2.0
    DOWNLOAD_ONLY YES)
add_library(zstr INTERFACE)
add_library(zstr::zstr ALIAS zstr)
target_include_directories(zstr SYSTEM INTERFACE ${zstr_SOURCE_DIR}/src)
target_link_libraries(zstr INTERFACE zlib)

CPMAddPackage(
    NAME eigen
    GITHUB_REPOSITORY eigen-mirror/eigen
    GIT_TAG 3.4.0
    OPTIONS
    "EIGEN_BUILD_DOC OFF"
    "EIGEN_BUILD_PKGCONFIG OFF")

# Header-only parser for the migration-period `next` entry point.
CPMAddPackage(
    NAME CLI11
    GITHUB_REPOSITORY CLIUtils/CLI11
    GIT_TAG v2.7.2
    OPTIONS
    "CLI11_BUILD_EXAMPLES OFF"
    "CLI11_BUILD_TESTS OFF"
    "CLI11_BUILD_DOCS OFF"
    "CLI11_INSTALL OFF")

# gcta_cli's version banner uses fmt directly; spdlog below reuses this header-only target
# instead of compiling its bundled copy.
CPMAddPackage(
    NAME fmt
    GITHUB_REPOSITORY fmtlib/fmt
    GIT_TAG 11.2.0
    EXCLUDE_FROM_ALL YES
    OPTIONS
    "FMT_DOC OFF"
    "FMT_TEST OFF"
    "FMT_INSTALL OFF")

CPMAddPackage(
    NAME spdlog
    GITHUB_REPOSITORY gabime/spdlog
    GIT_TAG v1.15.3
    EXCLUDE_FROM_ALL YES
    OPTIONS
    "SPDLOG_BUILD_EXAMPLE OFF"
    "SPDLOG_BUILD_TESTS OFF"
    "SPDLOG_BUILD_BENCH OFF"
    "SPDLOG_SYSTEM_INCLUDES ON"
    "SPDLOG_FMT_EXTERNAL_HO ON")

CPMAddPackage(
    NAME zstd
    GITHUB_REPOSITORY facebook/zstd
    GIT_TAG v1.5.6
    SOURCE_SUBDIR "build/cmake"
    EXCLUDE_FROM_ALL YES
    OPTIONS
    "ZSTD_BUILD_PROGRAMS OFF"
    "ZSTD_BUILD_TESTS OFF"
    "ZSTD_BUILD_SHARED OFF"
    "ZSTD_BUILD_CONTRIB OFF"
    "ZSTD_BUILD_DICTBUILDER OFF"
    "ZSTD_LEGACY_SUPPORT OFF"
    "ZSTD_MULTITHREAD_SUPPORT OFF")

CPMAddPackage(
    NAME Boost
    VERSION 1.86.0
    URL https://github.com/boostorg/boost/releases/download/boost-1.86.0/boost-1.86.0-cmake.tar.xz
    URL_HASH SHA256=2c5ec5edcdff47ff55e27ed9560b0a0b94b07bd07ed9928b476150e16b0efc57
    OPTIONS "BOOST_ENABLE_CMAKE ON"
    "BUILD_SHARED_LIBS OFF"
    "BOOST_INCLUDE_LIBRARIES algorithm\\\;math\\\;crc")

CPMAddPackage(
    NAME sqlite
    URL https://www.sqlite.org/2024/sqlite-amalgamation-3460000.zip
    URL_HASH SHA256=712a7d09d2a22652fb06a49af516e051979a3984adb067da86760e60ed51a7f5)
add_library(sqlite3 STATIC ${sqlite_SOURCE_DIR}/sqlite3.c)
target_include_directories(sqlite3 PUBLIC ${sqlite_SOURCE_DIR})
# SQLite is only used by single-threaded read-only .bgi index scans.
target_compile_definitions(sqlite3 PRIVATE
    SQLITE_THREADSAFE=0
    SQLITE_DEFAULT_MEMSTATUS=0
    SQLITE_OMIT_DEPRECATED
    SQLITE_DQS=0)

find_package(Threads REQUIRED)

if(LINUX)
    # NOTE: Install gsl with your system package manager. Windows and macOS
    # evaluate acat's gamma weights with C99 tgamma directly.
    find_package(GSL REQUIRED)
endif()
