cmake_minimum_required(VERSION 3.16)

project(GCTA2 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_C_STANDARD 17)

set(CMAKE_INCLUDE_CURRENT_DIR ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(CMAKE_COMPILER_IS_GNUCC)
    message("Compiling by GCC ${CMAKE_CXX_COMPILER_VERSION}")
    if(NOT (CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 6.0))
        message(FATAL_ERROR "GCTA can't build without GCC version >= 6.1")
    endif()
elseif("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
    message("Compiling by Clang ${CMAKE_CXX_COMPILER_VERSION}")
    if(NOT (CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 8.0))
        message(FATAL_ERROR "GCTA can't build without Clang version >= 8.0")
    endif()
else()
    message(FATAL_ERROR "GCTA can only compile with GCC or Clang")
endif()

if(UNIX AND NOT APPLE)
    set(LINUX TRUE)
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE RELEASE)
    message("Setting to release build")
endif()

option(GCTA_BUILD_TESTING "Build GCTA regression tests" ON)
set(GCTA_SANITIZE "" CACHE STRING "Enable sanitizers, e.g. address,undefined")
if(GCTA_SANITIZE)
    add_compile_options(-fsanitize=${GCTA_SANITIZE} -fno-omit-frame-pointer)
    add_link_options(-fsanitize=${GCTA_SANITIZE})
endif()
option(GCTA_COVERAGE "Enable GCC gcov coverage instrumentation" OFF)
if(GCTA_COVERAGE)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "GCTA_COVERAGE currently requires GCC")
    endif()
    add_compile_options(--coverage -fprofile-abs-path -O1 -g)
    add_link_options(--coverage)
endif()
# Opt-in SYRK for the typed GRM product: builds the lower triangle with
# cblas_*syrk instead of GEMM. The default GEMM path stays bit-pinned to the
# legacy artifacts; the SYRK path writes only the lower triangle and low-bit
# accumulation may differ from the GEMM result.
option(GCTA_GRM_SYRK "Use lower-triangular SYRK for the typed GRM product; low-bit accumulation may differ" OFF)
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

CPMAddPackage("gh:eigen-mirror/eigen#3.4.0")
CPMAddPackage("gh:yixuan/spectra@1.1.0")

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

CPMAddPackage(
    NAME spdlog
    GITHUB_REPOSITORY gabime/spdlog
    GIT_TAG v1.15.3
    EXCLUDE_FROM_ALL YES
    OPTIONS
    "SPDLOG_BUILD_EXAMPLE OFF"
    "SPDLOG_BUILD_TESTS OFF"
    "SPDLOG_BUILD_BENCH OFF"
    "SPDLOG_SYSTEM_INCLUDES ON")

CPMAddPackage(
    NAME zstd
    GITHUB_REPOSITORY facebook/zstd
    GIT_TAG v1.5.6
    SOURCE_SUBDIR "build/cmake"
    EXCLUDE_FROM_ALL YES
    OPTIONS
    "ZSTD_BUILD_PROGRAMS OFF"
    "ZSTD_BUILD_TESTS OFF"
    "ZSTD_BUILD_SHARED ON")

CPMAddPackage(
    NAME Boost
    VERSION 1.86.0
    URL https://github.com/boostorg/boost/releases/download/boost-1.86.0/boost-1.86.0-cmake.tar.xz
    URL_HASH SHA256=2c5ec5edcdff47ff55e27ed9560b0a0b94b07bd07ed9928b476150e16b0efc57
    OPTIONS "BOOST_ENABLE_CMAKE ON"
    "BUILD_SHARED_LIBS OFF"
    "BOOST_INCLUDE_LIBRARIES algorithm\\\;math\\\;crc")
set(CMAKE_TLS_VERIFY OFF)

CPMAddPackage(
    NAME sqlite
    URL https://www.sqlite.org/2024/sqlite-amalgamation-3460000.zip
    URL_HASH SHA256=712a7d09d2a22652fb06a49af516e051979a3984adb067da86760e60ed51a7f5)
add_library(sqlite3 STATIC ${sqlite_SOURCE_DIR}/sqlite3.c)
target_include_directories(sqlite3 PUBLIC ${sqlite_SOURCE_DIR})

find_package(Threads REQUIRED)

if(NOT WIN32)
    # NOTE: Install gsl with your system package manager
    find_package(GSL REQUIRED)
endif()

if(APPLE)
    # Use manual flags for OpenMP with Apple Clang
    set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_C_INCLUDE_DIR "/opt/homebrew/opt/libomp/include")
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "/opt/homebrew/opt/libomp/include")
    set(OpenMP_omp_LIBRARY "/opt/homebrew/opt/libomp/lib/libomp.dylib")
endif()

if(LINUX)
    if(NOT MKL_DIR)
        set(MKL_DIR "/opt/intel/mkl/lib/intel64/cmake/mkl")
    endif()
    set(MKL_INTERFACE "lp64")
    set(MKL_THREADING "gnu_thread")
    find_package(MKL REQUIRED)
endif()

if(LINUX)
    # Select the MKL backend for Eigen in every translation unit. Weak template
    # instantiations are shared across objects at link time, so a translation
    # unit compiled without the backend can supply a non-MKL copy of an Eigen
    # kernel to the whole binary and make the numerics depend on link order.
    add_compile_definitions(EIGEN_USE_MKL_ALL)
endif()

if(WIN32)
    set(OpenMP_omp_LIBRARY "${LLVM_ROOT}/lib/libomp.lib")
    set(OpenMP_C_FLAGS "-fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_CXX_FLAGS "-fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "${LLVM_ROOT}/lib/clang/20/include")

    if(NOT MKL_DIR)
        set(MKL_DIR "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
    endif()
    set(MKL_INTERFACE "lp64")
    find_package(MKL REQUIRED)
endif()

find_package(OpenMP REQUIRED)

function(gcta_enable_project_warnings target)
    if(CMAKE_CXX_COMPILER_ID STREQUAL GNU OR CMAKE_CXX_COMPILER_ID STREQUAL Clang)
        target_compile_options(${target} PRIVATE -Wshadow -Wsign-compare)
    endif()
endfunction()

set(COMMON_INCLUDES ${CMAKE_SOURCE_DIR}/include)
set(MAIN_SOURCE "${CMAKE_SOURCE_DIR}/src/main.cpp")

file(GLOB_RECURSE SRCS CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")
list(REMOVE_ITEM SRCS "${MAIN_SOURCE}")
# The linalg operator sources build as the explicit gcta_linalg and
# gcta_linalg_cpu targets below instead of one library per source file.
list(FILTER SRCS EXCLUDE REGEX "${CMAKE_SOURCE_DIR}/src/linalg/")
list(APPEND SRCS "${CMAKE_SOURCE_DIR}/src/analysis/fastbat/acat.c")

set(GCTA_LIBS "")
foreach(lib_src ${SRCS})
    get_filename_component(file_name "${lib_src}" NAME_WE)
    string(TOLOWER ${file_name} lib_name)
    add_library(${lib_name} "${lib_src}")
    gcta_enable_project_warnings(${lib_name})

    target_include_directories(${lib_name} PUBLIC
        ${COMMON_INCLUDES}
        ${MKL_INCLUDE}
        # PLINK2.0 pgen library.
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/include"
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/simde")

    target_link_libraries(${lib_name}
        Boost::algorithm Boost::math Boost::crc
        Eigen3::Eigen
        Spectra
        sqlite3)

    if(LINUX)
        target_link_libraries(${lib_name} MKL::MKL)
    endif()

    list(APPEND GCTA_LIBS ${lib_name})
endforeach(lib_src)

target_link_libraries(logger spdlog::spdlog_header_only)
target_link_libraries(numeric_backend logger)
target_link_libraries(optionfile logger)
target_link_libraries(file_utils logger)
target_link_libraries(matrix_inverse logger)
target_link_libraries(statlib logger)
target_link_libraries(pheno logger optionfile vector_utils)
target_link_libraries(marker logger optionfile vector_utils)
target_link_libraries(bgenpayload logger zlib libzstd)
target_link_libraries(bgenvariant bgenpayload logger)
target_link_libraries(rawillumina logger)
target_link_libraries(dosagemap logger idlist string_utils)
target_link_libraries(bimfile string_utils)
target_link_libraries(plinkwriter logger)
target_link_libraries(genotypetextwriter logger zfstream)
target_link_libraries(genotypedata
    population remldesign remlinput remlsamplelayout snpblup cojo associationsummary string_utils
    distributions genotypematrix genotypevector idmap multifilemerge snpfilter snpset annotationfile
    bedfile bimfile dosagemap famfile genotypetextwriter idlist plinkwriter logger vector_utils zfstream)
target_link_libraries(genotypegrm genotypedata densegrm grmmanipulation grmmerge logger)
target_link_libraries(genotypemkl genotypedata mlmagenotype mlmagrm logger)
target_link_libraries(genotypesummary
    genotypedata cojo associationsummary distributions logger statlib string_utils)
target_link_libraries(densegrm logger zfstream)
target_link_libraries(geno pheno marker logger threadpool optionfile bgenvariant)
target_link_libraries(covar pheno logger optionfile vector_utils statlib)
target_link_libraries(grm geno logger numeric_backend optionfile file_utils vector_utils)
target_link_libraries(he logger statlib)
target_link_libraries(geneticdistance logger string_utils)
target_link_libraries(cojo distributions logger Eigen3::Eigen statlib)
target_link_libraries(pcadjust statlib)
target_link_libraries(gwassimulation logger string_utils Eigen3::Eigen statlib)
target_link_libraries(gwassimulationworkflow genotypedata gwassimulation random_normal logger string_utils)
target_link_libraries(hebivariate distributions logger Eigen3::Eigen string_utils)
target_link_libraries(heregression distributions logger Eigen3::Eigen)
target_link_libraries(heanalysis
    grmmerge remlinput remlsamplelayout hebivariate heregression idlist idmap string_utils logger)
target_link_libraries(bivariateremlworkflow
    annotationfile bivariatereml densegrm grmmanipulation grmmerge idlist idmap remlanalysis
    remlcasecontrol remlcomponentnames remldesign remlinput remlsamplelayout string_utils logger)
target_link_libraries(univariateremlworkflow
    annotationfile densegrm grmalignment grmmanipulation grmmerge idlist idmap remlanalysis remlbending
    remlcasecontrol remlcomponentnames remldesign remldiagonal remlenvironment remlinput
    remlreducedmodel remlresidual remlsamplelayout withinfamilyreml string_utils logger)
target_link_libraries(grmpruning logger)
target_link_libraries(grmalignment logger densegrm grmmerge idmap string_utils)
target_link_libraries(grmbuilder logger densegrm gcta_linalg_cpu)
# The SYRK product is a build-time choice of the GRM builder alone: the
# definition stays PRIVATE so no other target, legacy or typed, sees it.
target_compile_definitions(grmbuilder PRIVATE $<$<BOOL:${GCTA_GRM_SYRK}>:GCTA_GRM_SYRK>)
target_link_libraries(grmconstructionworkflow genotypedata grmbuilder logger)
target_link_libraries(grmmanipulation Eigen3::Eigen)
target_link_libraries(grmworkflow
    annotationfile densegrm grmmanipulation grmmerge grmpruning idlist idmap logger pca)
target_link_libraries(linearregression distributions logger Eigen3::Eigen)
target_link_libraries(mlma distributions logger Eigen3::Eigen)
target_link_libraries(mlmaloco mlma)
target_link_libraries(mlmaworkflow
    genotypedata genotypegrm genotypemkl mlma mlmaloco remlanalysis remlcomponentnames remldesign
    remlinput remlsamplelayout withinfamilyreml grmalignment remlenvironment logger string_utils)
target_link_libraries(mlmagenotype logger)
target_link_libraries(mlmagrm logger)
target_link_libraries(mbat sbat distributions logger Eigen3::Eigen)
target_link_libraries(ldmax ldscore logger Eigen3::Eigen)
target_link_libraries(ldmultiscore ldscore logger Eigen3::Eigen)
target_link_libraries(ldregion ldscore logger Eigen3::Eigen)
target_link_libraries(ldpruning logger)
target_link_libraries(ldscore logger Eigen3::Eigen)
target_link_libraries(ldsearch linearregression logger statlib)
target_link_libraries(ldworkflow
    genotypedata genotypemkl grmmerge ldmax ldmultiscore ldpruning ldregion ldscore ldsearch
    snpset logger string_utils)
target_link_libraries(snpblup logger Eigen3::Eigen string_utils)
target_link_libraries(snpblupworkflow genotypedata snpblup logger)
target_link_libraries(cojoworkflow genotypedata genotypesummary cojo sblup logger)
target_link_libraries(sbatworkflow genotypedata genotypesummary sbat logger)
target_link_libraries(mbatworkflow genotypedata genotypesummary mbat logger)
target_link_libraries(pcadjustworkflow genotypedata pcadjust summaryfile summarydata logger)
target_link_libraries(sblup logger Eigen3::Eigen)
target_link_libraries(sbat distributions logger Eigen3::Eigen string_utils)
target_link_libraries(withinfamilyreml logger Eigen3::Eigen)
target_link_libraries(grmconversion logger densegrm grmmerge)
target_link_libraries(grmmerge logger densegrm idmap string_utils)
target_link_libraries(pca logger)
target_link_libraries(pcaloading logger)
target_link_libraries(pcprojectworkflow
    genotypedata pcaloading projectloading remlsamplelayout logger)
target_link_libraries(projectloading logger)
target_link_libraries(population logger)
target_link_libraries(populationworkflow genotypedata population remldesign)
target_link_libraries(spa statlib)
target_link_libraries(distributions logger dcdflib statlib)
target_link_libraries(sparsegrm pheno logger vector_utils)
target_link_libraries(fastfam
    covar geno marker pheno logger optionfile statlib vector_utils he spa sparsegrm)
target_link_libraries(ld geno logger statlib string_utils vector_utils)
target_link_libraries(expressiondata logger)
target_link_libraries(zfstream zlib)
target_link_libraries(relationshipio logger zlib)
target_link_libraries(erm expressiondata relationshipio)
target_link_libraries(ecojo expressiondata matrix_inverse statlib)
target_link_libraries(referencedata geno marker pheno logger)
target_link_libraries(summarydata logger statlib)
target_link_libraries(summaryfile logger string_utils statlib)
target_link_libraries(annotationfile logger)
target_link_libraries(multifilemerge logger string_utils)
target_link_libraries(associationsummary logger)
target_link_libraries(bivariatereml remlsamplelayout remlbending logger)
target_link_libraries(remlcasecontrol logger statlib)
target_link_libraries(remlsamplelayout logger)
target_link_libraries(remlbending logger)
target_link_libraries(remldesign logger)
target_link_libraries(remldiagonal logger)
target_link_libraries(remlenvironment remldesign logger)
target_link_libraries(remlinversion remlbending logger)
target_link_libraries(remlinformation logger)
target_link_libraries(remlinitialization logger)
target_link_libraries(remlinput logger string_utils)
target_link_libraries(remlfixedcorrelation remloptimizer bivariatereml logger)
target_link_libraries(remlreducedmodel remloptimizer remlinitialization logger)
target_link_libraries(remlreport remlsummary bivariatereml liabilityscale distributions logger)
target_link_libraries(remlprediction logger)
target_link_libraries(remlupdates remlinformation)
target_link_libraries(remloptimizer
    remlconstraints remlinformation remlinversion remlupdates bivariatereml withinfamilyreml
    logger)
target_link_libraries(remlanalysis
    remlinitialization remloptimizer remlreducedmodel remlfixedcorrelation remlprediction
    remlsummary remlreport remlinversion bivariatereml logger)

add_executable(gcta64 ${MAIN_SOURCE})
gcta_enable_project_warnings(gcta64)

add_subdirectory(third_party)
target_link_libraries(sharedloader genotypedata nextoptions logger)
target_link_libraries(typedrunners
    batcli blupsnpcli cojocli datacli eqtlcli fastgwacli grmcli hapmapdistancecli hecli ldcli
    mlmacli mrcli populationcli remlcli simulationcli nextoptions optionfile sharedloader
    acat bivariateremlworkflow cojoworkflow covar ecojo erm fastfam geneticdistance geno
    genotypedata gsmr grm grmalignment grmconstructionworkflow grmconversion grmmerge grmworkflow
    gwassimulationworkflow heanalysis ld ldworkflow mbatworkflow mlmaworkflow mtcojo
    pcadjustworkflow pcprojectworkflow populationworkflow rawillumina sbatworkflow snpblupworkflow
    univariateremlworkflow marker pheno logger memory_info numeric_backend random_normal)
target_link_libraries(cojocli CLI11::CLI11 nextoptions)
target_link_libraries(datacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(grmcli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(populationcli CLI11::CLI11 nextoptions)
target_link_libraries(batcli CLI11::CLI11 nextoptions)
target_link_libraries(hapmapdistancecli CLI11::CLI11 nextoptions)
target_link_libraries(ldcli CLI11::CLI11 nextoptions)
target_link_libraries(blupsnpcli CLI11::CLI11 nextoptions)
target_link_libraries(simulationcli CLI11::CLI11 nextoptions)
target_link_libraries(remloptions CLI11::CLI11 nextoptions)
target_link_libraries(remlcli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(hecli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(mlmacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(fastgwacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(mrcli CLI11::CLI11 nextoptions mroptions)
target_link_libraries(eqtlcli CLI11::CLI11 nextoptions erm ecojo)
# run_next_* entry points are implemented in typedrunners; the cli headers
# stay direct for what nextcli includes.
target_link_libraries(nextcli cojocli datacli grmcli populationcli batcli remlcli hecli mlmacli fastgwacli ldcli simulationcli hapmapdistancecli mrcli eqtlcli blupsnpcli logger typedrunners)
target_link_libraries(nextoptions CLI11::CLI11)
target_link_libraries(mroptions logger)
target_link_libraries(mtcojo mroptions summarydata referencedata distributions statlib zfstream)
target_link_libraries(gsmr mroptions mtcojo zfstream)

set(GCTA_TARGETS gcta64 ${GCTA_LIBS})
function(targets_includes targets include_dir)
    foreach(target IN LISTS ${targets})
        target_include_directories(${target} PRIVATE ${include_dir})
    endforeach()
endfunction()

targets_includes(GCTA_TARGETS ${zstd_SOURCE_DIR}/lib)
targets_includes(GCTA_TARGETS ${zlib_SOURCE_DIR})
targets_includes(GCTA_TARGETS ${zlib_BINARY_DIR})

if(NOT WIN32)
    targets_includes(GCTA_TARGETS ${GSL_INCLUDE_DIRS})
endif()

if(APPLE)
    # For Eigen backend, OpenBLAS, LAPACK
    # Get macOS SDK path
    execute_process(
        COMMAND xcrun --sdk macosx --show-sdk-path
        OUTPUT_VARIABLE MACOSX_SDK_PATH
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    set(VECLIB_INCLUDE_DIR "${MACOSX_SDK_PATH}/System/Library/Frameworks/Accelerate.framework/Frameworks/vecLib.framework/Headers")
    set(OPENBLAS_INCLUDE_DIR "/opt/homebrew/opt/openblas/include")

    targets_includes(GCTA_TARGETS ${VECLIB_INCLUDE_DIR})
    targets_includes(GCTA_TARGETS ${OPENBLAS_INCLUDE_DIR})

    target_link_libraries(gcta64 OpenMP::OpenMP_CXX)
    foreach(gcta_lib ${GCTA_LIBS})
        target_link_libraries(${gcta_lib} OpenMP::OpenMP_CXX)
    endforeach()

    find_library(ACCELERATE_LIBRARY Accelerate)
    target_link_libraries(gcta64 ${ACCELERATE_LIBRARY})
    foreach(gcta_lib ${GCTA_LIBS})
        target_link_libraries(${gcta_lib} ${ACCELERATE_LIBRARY})
    endforeach()
endif()

# The linalg operator library is layered instead of one library per source:
# gcta_linalg is backend independent, and gcta_linalg_cpu adds the CPU kernels
# (folded product, GEMM) and their factories. Eigen sees the same backend
# selection as every other translation unit through the global definitions, so
# the weakly linked Eigen kernels stay consistent; OpenMP belongs only to the
# CPU backend source.
add_library(gcta_linalg STATIC
    src/linalg/BatchCG.cpp
    src/linalg/CovariateProjector.cpp)
add_library(gcta_linalg_cpu STATIC
    src/linalg/backends/cpu/BackendCpu.cpp
    src/linalg/backends/cpu/GemmCpu.cpp
    src/linalg/backends/cpu/HostFolded.cpp
    src/linalg/backends/cpu/SyrkCpu.cpp)
foreach(linalg_target gcta_linalg gcta_linalg_cpu)
    gcta_enable_project_warnings(${linalg_target})
    target_include_directories(${linalg_target} PUBLIC ${COMMON_INCLUDES} ${MKL_INCLUDE})
    target_link_libraries(${linalg_target} PUBLIC Eigen3::Eigen)
    if(NOT APPLE)
        target_link_libraries(${linalg_target} PUBLIC MKL::MKL)
    else()
        target_link_libraries(${linalg_target} PUBLIC ${ACCELERATE_LIBRARY})
        # GemmCpu reads the platform cblas declarations through the same
        # Accelerate/OpenBLAS headers the math-linked tests use.
        if(linalg_target STREQUAL gcta_linalg_cpu)
            target_include_directories(gcta_linalg_cpu PRIVATE ${VECLIB_INCLUDE_DIR} ${OPENBLAS_INCLUDE_DIR})
        endif()
    endif()
endforeach()
# gcta_linalg stays PUBLIC so consumers inherit the operator layer. OpenMP
# links PRIVATE: HostFolded's translation unit compiles with -fopenmp, while
# consumers inherit only the link runtime through CMake's LINK_ONLY interface,
# never the -fopenmp compile options.
target_link_libraries(gcta_linalg_cpu PUBLIC gcta_linalg)
target_link_libraries(gcta_linalg_cpu PRIVATE OpenMP::OpenMP_CXX)
# The folded header is private to the CPU backend.
target_include_directories(gcta_linalg_cpu PRIVATE "${CMAKE_SOURCE_DIR}/src/linalg/backends/cpu")

target_include_directories(gcta64 PRIVATE
    ${COMMON_INCLUDES}
    ${MKL_INCLUDE})

target_include_directories(Pgenlib PRIVATE ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})

target_link_libraries(gcta64
    ${GCTA_LIBS} Pgenlib sqlite3 libzstd Threads::Threads zlib ${CMAKE_DL_LIBS})

if(NOT APPLE)
    target_link_libraries(gcta64 MKL::MKL)
endif()

if(NOT WIN32)
    target_link_libraries(gcta64 GSL::gsl)
endif()

if(GCTA_BUILD_TESTING)
    enable_testing()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_subdirectory(tests)
endif()

if(EXISTS "${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json")
    execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json
        ${CMAKE_CURRENT_SOURCE_DIR}/compile_commands.json
    )
endif()

# List all targets
get_property(imported_targets DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" PROPERTY IMPORTED_TARGETS)
foreach(target IN LISTS imported_targets)
    message(STATUS "imported target: ${target}")
endforeach()

get_property(local_targets DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY BUILDSYSTEM_TARGETS)
foreach(t IN LISTS local_targets)
    message(STATUS "built target: ${t}")
endforeach()

# Installation
if(LINUX)
    set_target_properties(gcta64 PROPERTIES
        INSTALL_RPATH "$ORIGIN/../lib"
        INSTALL_RPATH_USE_LINK_PATH TRUE)

    # Targets
    install(TARGETS gcta64 dcdflib ${GCTA_LIBS}
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib)

    # Resource
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.desktop
        DESTINATION share/applications)
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.png
        DESTINATION share/icons/hicolor/256x256/apps)
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.svg
        DESTINATION share/icons/hicolor/scalable/apps)
elseif(WIN32)
    install(TARGETS gcta64 dcdflib ${GCTA_LIBS} DESTINATION bin)

    file(GLOB RUNTIME_DLLS "${CMAKE_BINARY_DIR}/*.dll")
    install(FILES
        ${RUNTIME_DLLS}
        ${zlib_BINARY_DIR}/zlib.dll
        # Intel MKL
        ${MKL_ROOT}/bin/mkl_intel_thread.2.dll
        ${MKL_ROOT}/bin/mkl_avx2.2.dll
        ${MKL_ROOT}/bin/mkl_core.2.dll
        ${MKL_ROOT}/../../compiler/latest/bin/libiomp5md.dll
        DESTINATION bin)
elseif(APPLE)
    set(CMAKE_INSTALL_RPATH "@executable_path/../lib")
    set(CMAKE_BUILD_WITH_INSTALL_RPATH OFF)
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH OFF)

    # 安装目标可执行文件和库
    install(TARGETS gcta64 dcdflib ${GCTA_LIBS}
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib)

    install(DIRECTORY ${zlib_BINARY_DIR}/
        DESTINATION lib
        FILES_MATCHING
        PATTERN "libz.*.dylib")
endif()
