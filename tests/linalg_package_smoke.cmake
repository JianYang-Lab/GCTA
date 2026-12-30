# Builds and installs the standalone gcta::linalg project for each math
# backend variant, then configures, builds and runs the consumer project in
# tests/linalg_package_consumer against every installed package. An install
# prefix passed for a variant is validated as it is instead of being built.
#
# Required:
#   GCTA_LINALG_SOURCE_DIR   the linalg/ directory of the GCTA source tree
#   GCTA_LINALG_WORK_DIR     scratch directory; its contents are replaced
# Optional:
#   GCTA_LINALG_VARIANTS     math backends to cover (default mkl and eigen on
#                            Linux, eigen on macOS)
#   GCTA_LINALG_PREFIX_MKL, GCTA_LINALG_PREFIX_EIGEN
#                            installed packages to validate as they are
#   GCTA_LINALG_ARCH         -march policy for the builds (default auto)
#   GCTA_LINALG_JOBS         parallel build jobs (default 4)
#   CMAKE_GENERATOR, MKL_DIR, Eigen3_DIR, CPM_SOURCE_CACHE, GCTA_LIBOMP_ROOT
#                            forwarded to the package and consumer configure steps

cmake_minimum_required(VERSION 3.16)

foreach(_gcta_linalg_required GCTA_LINALG_SOURCE_DIR GCTA_LINALG_WORK_DIR)
    if(NOT DEFINED ${_gcta_linalg_required})
        message(FATAL_ERROR "${_gcta_linalg_required} is required")
    endif()
endforeach()
unset(_gcta_linalg_required)

if(NOT DEFINED CMAKE_GENERATOR)
    set(CMAKE_GENERATOR "Unix Makefiles")
endif()
if(NOT DEFINED GCTA_LINALG_VARIANTS)
    if(APPLE)
        # The standalone project builds the Eigen fallback on macOS.
        set(GCTA_LINALG_VARIANTS eigen)
    else()
        set(GCTA_LINALG_VARIANTS mkl eigen)
    endif()
endif()
if(NOT DEFINED GCTA_LINALG_ARCH)
    set(GCTA_LINALG_ARCH auto)
endif()
if(NOT DEFINED GCTA_LINALG_JOBS)
    set(GCTA_LINALG_JOBS 4)
endif()

file(REMOVE_RECURSE "${GCTA_LINALG_WORK_DIR}")
file(MAKE_DIRECTORY "${GCTA_LINALG_WORK_DIR}")

# Runs a command and stops at its first failure.
function(run)
    execute_process(
        COMMAND ${ARGN}
        RESULT_VARIABLE _gcta_linalg_result
        OUTPUT_VARIABLE _gcta_linalg_output
        ERROR_VARIABLE _gcta_linalg_output
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_STRIP_TRAILING_WHITESPACE)
    if(NOT _gcta_linalg_result EQUAL 0)
        message(FATAL_ERROR
            "command failed with exit code ${_gcta_linalg_result}: ${ARGN}\n${_gcta_linalg_output}")
    endif()
endfunction()

# The settings every configure step of this test shares.
set(_gcta_linalg_configure_arguments)
foreach(_gcta_linalg_option MKL_DIR Eigen3_DIR CPM_SOURCE_CACHE GCTA_LIBOMP_ROOT)
    if(DEFINED ${_gcta_linalg_option})
        list(APPEND _gcta_linalg_configure_arguments "-D${_gcta_linalg_option}=${${_gcta_linalg_option}}")
    endif()
endforeach()
unset(_gcta_linalg_option)

function(check_variant variant)
    string(TOUPPER "${variant}" _gcta_linalg_variant_upper)
    set(_gcta_linalg_build "${GCTA_LINALG_WORK_DIR}/${variant}/build")
    set(_gcta_linalg_consumer_arguments)
    set(_gcta_linalg_eigen_config "")

    if(DEFINED GCTA_LINALG_PREFIX_${_gcta_linalg_variant_upper})
        set(_gcta_linalg_prefix "${GCTA_LINALG_PREFIX_${_gcta_linalg_variant_upper}}")
        message(STATUS "gcta_linalg package: checking the installed ${variant} variant at ${_gcta_linalg_prefix}")
    else()
        set(_gcta_linalg_prefix "${GCTA_LINALG_WORK_DIR}/${variant}/prefix")
        message(STATUS "gcta_linalg package: building the ${variant} variant")
        run("${CMAKE_COMMAND}"
            -S "${GCTA_LINALG_SOURCE_DIR}"
            -B "${_gcta_linalg_build}"
            -G "${CMAKE_GENERATOR}"
            -DCMAKE_BUILD_TYPE=Release
            "-DGCTA_LINALG_MATH_BACKEND=${variant}"
            "-DGCTA_LINALG_ARCH=${GCTA_LINALG_ARCH}"
            "-DCMAKE_INSTALL_PREFIX=${_gcta_linalg_prefix}"
            ${_gcta_linalg_configure_arguments})
        run("${CMAKE_COMMAND}" --build "${_gcta_linalg_build}" --parallel "${GCTA_LINALG_JOBS}")
        run("${CMAKE_COMMAND}" --install "${_gcta_linalg_build}")

        # The consumer provides Eigen again and, told no directory, searches
        # for it by itself, so it depends on what its own search reaches and
        # not on the Eigen the package was built with. The build tree records
        # what its configure found as Eigen3_DIR; find_package leaves NOTFOUND
        # there instead when the build fell back to the sources configured
        # below. An Eigen3_DIR from the command line still comes first.
        set(_gcta_linalg_eigen_dir "")
        if(NOT DEFINED Eigen3_DIR)
            file(STRINGS "${_gcta_linalg_build}/CMakeCache.txt" _gcta_linalg_eigen_dir_line
                REGEX "^Eigen3_DIR:")
            string(REGEX REPLACE "^[^=]*=" "" _gcta_linalg_eigen_dir "${_gcta_linalg_eigen_dir_line}")
            if(NOT IS_DIRECTORY "${_gcta_linalg_eigen_dir}")
                set(_gcta_linalg_eigen_dir "")
            endif()
        endif()
        if(_gcta_linalg_eigen_dir)
            list(APPEND _gcta_linalg_consumer_arguments "-DEigen3_DIR=${_gcta_linalg_eigen_dir}")
            message(STATUS "gcta_linalg package: the ${variant} consumer uses the Eigen configuration "
                "its build found at ${_gcta_linalg_eigen_dir}")
        endif()

        # The package build fetched the Eigen sources through CPM when no
        # Eigen3_DIR was given. It uses the headers only, so the consumer gets
        # a configuration of its own, without tests and without an entry in
        # the CMake user package registry; it is removed once the variant
        # passed.
        file(STRINGS "${_gcta_linalg_build}/CMakeCache.txt" _gcta_linalg_eigen_source_line
            REGEX "^GCTA_LINALG_EIGEN_SOURCE_DIR:")
        if(NOT _gcta_linalg_eigen_dir AND _gcta_linalg_eigen_source_line)
            string(REGEX REPLACE "^[^=]*=" "" _gcta_linalg_eigen_source "${_gcta_linalg_eigen_source_line}")
            set(_gcta_linalg_eigen_config "${GCTA_LINALG_WORK_DIR}/${variant}/eigen-config")
            run("${CMAKE_COMMAND}"
                -S "${_gcta_linalg_eigen_source}"
                -B "${_gcta_linalg_eigen_config}"
                -G "${CMAKE_GENERATOR}"
                -DBUILD_TESTING=OFF
                -DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON)
            list(APPEND _gcta_linalg_consumer_arguments "-DEigen3_DIR=${_gcta_linalg_eigen_config}")
        endif()
    endif()

    # The layout a consumer relies on: the public headers with the infra
    # headers they include, the five archives and one package configuration.
    foreach(_gcta_linalg_file
        include/linalg/DenseSolvers.h
        include/linalg/Gemm.h
        include/linalg/Syrk.h
        include/infra/numeric_backend.h
        include/infra/backend_selection.h
        "include/infra/backends/${variant}/blas.h")
        if(NOT EXISTS "${_gcta_linalg_prefix}/${_gcta_linalg_file}")
            message(FATAL_ERROR
                "the installed gcta_linalg package is missing ${_gcta_linalg_prefix}/${_gcta_linalg_file}")
        endif()
    endforeach()
    unset(_gcta_linalg_file)
    file(GLOB _gcta_linalg_archives "${_gcta_linalg_prefix}/lib*/libgcta_linalg*.a")
    file(GLOB _gcta_linalg_configs "${_gcta_linalg_prefix}/lib*/cmake/gcta_linalg/gcta_linalgConfig.cmake")
    list(LENGTH _gcta_linalg_archives _gcta_linalg_archive_count)
    list(LENGTH _gcta_linalg_configs _gcta_linalg_config_count)
    if(NOT _gcta_linalg_archive_count EQUAL 5)
        message(FATAL_ERROR
            "the installed gcta_linalg package has ${_gcta_linalg_archive_count} archives instead of 5: "
            "${_gcta_linalg_archives}")
    endif()
    if(NOT _gcta_linalg_config_count EQUAL 1)
        message(FATAL_ERROR
            "the installed gcta_linalg package has ${_gcta_linalg_config_count} package configurations "
            "instead of 1: ${_gcta_linalg_configs}")
    endif()

    # A package that names the tree it was built in only works there.
    file(GLOB _gcta_linalg_package_files
        "${_gcta_linalg_prefix}/lib*/cmake/gcta_linalg/*.cmake"
        "${_gcta_linalg_prefix}/include/infra/backend_selection.h")
    foreach(_gcta_linalg_file IN LISTS _gcta_linalg_package_files)
        file(READ "${_gcta_linalg_file}" _gcta_linalg_text)
        foreach(_gcta_linalg_build_path "${GCTA_LINALG_SOURCE_DIR}" "${GCTA_LINALG_WORK_DIR}")
            string(FIND "${_gcta_linalg_text}" "${_gcta_linalg_build_path}" _gcta_linalg_position)
            if(NOT _gcta_linalg_position EQUAL -1)
                message(FATAL_ERROR
                    "${_gcta_linalg_file} refers to the tree it was built in through ${_gcta_linalg_build_path}")
            endif()
        endforeach()
    endforeach()

    set(_gcta_linalg_consumer "${GCTA_LINALG_WORK_DIR}/${variant}/consumer")
    run("${CMAKE_COMMAND}"
        -S "${GCTA_LINALG_SOURCE_DIR}/../tests/linalg_package_consumer"
        -B "${_gcta_linalg_consumer}"
        -G "${CMAKE_GENERATOR}"
        -DCMAKE_BUILD_TYPE=Release
        "-DCMAKE_PREFIX_PATH=${_gcta_linalg_prefix}"
        ${_gcta_linalg_consumer_arguments}
        ${_gcta_linalg_configure_arguments})
    run("${CMAKE_COMMAND}" --build "${_gcta_linalg_consumer}" --parallel "${GCTA_LINALG_JOBS}")

    execute_process(
        COMMAND "${_gcta_linalg_consumer}/linalg_package_consumer_test"
        RESULT_VARIABLE _gcta_linalg_result
        OUTPUT_VARIABLE _gcta_linalg_output
        ERROR_VARIABLE _gcta_linalg_output
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_STRIP_TRAILING_WHITESPACE)
    if(NOT _gcta_linalg_result EQUAL 0)
        message(FATAL_ERROR
            "the consumer of the ${variant} package failed with exit code ${_gcta_linalg_result}:\n"
            "${_gcta_linalg_output}")
    endif()
    # The backend name comes from the archive's numeric backend, so it shows
    # which math library the installed package routes through.
    if(variant STREQUAL "mkl")
        set(_gcta_linalg_fragments "backend=MKL")
    else()
        set(_gcta_linalg_fragments "backend=EIGEN")
    endif()
    list(APPEND _gcta_linalg_fragments "gemm=1" "syrk=1" "eigen=1" "cholesky=1")
    foreach(_gcta_linalg_fragment IN LISTS _gcta_linalg_fragments)
        string(FIND "${_gcta_linalg_output}" "${_gcta_linalg_fragment}" _gcta_linalg_position)
        if(_gcta_linalg_position EQUAL -1)
            message(FATAL_ERROR
                "the consumer of the ${variant} package did not report '${_gcta_linalg_fragment}': "
                "${_gcta_linalg_output}")
        endif()
    endforeach()
    if(variant STREQUAL "eigen")
        # Run the deterministic guard check first under an ambient limit of 1;
        # the test raises max threads to 4 itself through omp_set_num_threads.
        run("${CMAKE_COMMAND}" -E env "OMP_NUM_THREADS=1" "${_gcta_linalg_consumer}/numeric_backend_eigen_test")
        message(STATUS "numeric_backend_eigen_test (${variant} package, ambient OMP_NUM_THREADS=1): passed")
        foreach(_gcta_linalg_omp_header_test omp_header_after_backend_test omp_header_before_backend_test)
            run("${CMAKE_COMMAND}" -E env "OMP_NUM_THREADS=1"
                "${_gcta_linalg_consumer}/${_gcta_linalg_omp_header_test}")
        endforeach()
        unset(_gcta_linalg_omp_header_test)
        message(STATUS "omp.h include-order tests without OpenMP compile options (${variant} package): passed")
    endif()
    # Pin OpenMP max threads to 4 explicitly so the folded num_threads=1 check
    # exercises a nested team from a size-1 outer region regardless of the
    # environment ctest or package_linalg.sh inherited.
    execute_process(
        COMMAND "${CMAKE_COMMAND}" -E env "OMP_NUM_THREADS=4"
            "${_gcta_linalg_consumer}/linalg_folded_threads_test"
        RESULT_VARIABLE _gcta_folded_result
        OUTPUT_VARIABLE _gcta_folded_output
        ERROR_VARIABLE _gcta_folded_output
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_STRIP_TRAILING_WHITESPACE)
    if(NOT _gcta_folded_result EQUAL 0)
        message(FATAL_ERROR
            "linalg_folded_threads_test for the ${variant} package failed with exit code "
            "${_gcta_folded_result}:\n${_gcta_folded_output}")
    endif()
    message(STATUS "linalg_folded_threads_test (${variant}):\n${_gcta_folded_output}")
    if(_gcta_linalg_eigen_config)
        file(REMOVE_RECURSE "${_gcta_linalg_eigen_config}")
    endif()
    message(STATUS "gcta_linalg package: the ${variant} variant passed at ${_gcta_linalg_prefix}")
endfunction()

foreach(_gcta_linalg_variant IN LISTS GCTA_LINALG_VARIANTS)
    check_variant("${_gcta_linalg_variant}")
endforeach()

message(STATUS "gcta_linalg package smoke passed for: ${GCTA_LINALG_VARIANTS}")
