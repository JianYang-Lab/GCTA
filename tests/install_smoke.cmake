if(NOT DEFINED GCTA_INSTALL_TEST_BINARY_DIR)
    message(FATAL_ERROR "GCTA_INSTALL_TEST_BINARY_DIR is required")
endif()
if(NOT DEFINED GCTA_INSTALL_TEST_PREFIX)
    message(FATAL_ERROR "GCTA_INSTALL_TEST_PREFIX is required")
endif()
if(NOT DEFINED GCTA_INSTALL_TEST_WORK)
    message(FATAL_ERROR "GCTA_INSTALL_TEST_WORK is required")
endif()
if(NOT DEFINED GCTA_INSTALL_TEST_DATA)
    message(FATAL_ERROR "GCTA_INSTALL_TEST_DATA is required")
endif()

# Install into a clean root: the archive check below must reflect this
# installation, not leftovers from older install rules.
set(install_root "${GCTA_INSTALL_TEST_WORK}/root")
file(REMOVE_RECURSE "${install_root}")
set(ENV{DESTDIR} "${install_root}")
execute_process(
    COMMAND "${CMAKE_COMMAND}" --install "${GCTA_INSTALL_TEST_BINARY_DIR}" --config Release
    RESULT_VARIABLE install_result
    OUTPUT_VARIABLE install_output
    ERROR_VARIABLE install_error
)
unset(ENV{DESTDIR})
if(NOT install_result EQUAL 0)
    message(FATAL_ERROR "Installation failed:\n${install_output}\n${install_error}")
endif()

# The install contract is runtime-only: no static archive may appear under
# the installed prefix's lib directory.
file(GLOB_RECURSE installed_archives
    LIST_DIRECTORIES FALSE
    "${install_root}${GCTA_INSTALL_TEST_PREFIX}/lib/*.a"
    "${install_root}${GCTA_INSTALL_TEST_PREFIX}/lib/*.lib")
if(installed_archives)
    message(FATAL_ERROR "Static archives installed under lib:\n${installed_archives}")
endif()

set(installed_gcta "${install_root}${GCTA_INSTALL_TEST_PREFIX}/bin/gcta64")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env --unset=LD_LIBRARY_PATH --unset=DYLD_LIBRARY_PATH
        "${installed_gcta}"
        grm
        build
        --bfile
        "${GCTA_INSTALL_TEST_DATA}/gcta_legacy/toy"
        --out "${GCTA_INSTALL_TEST_WORK}/smoke"
        --threads 1
    RESULT_VARIABLE smoke_result
    OUTPUT_VARIABLE smoke_output
    ERROR_VARIABLE smoke_error
)
if(NOT smoke_result EQUAL 0)
    message(FATAL_ERROR "Installed GCTA failed:\n${smoke_output}\n${smoke_error}")
endif()
foreach(suffix IN ITEMS grm.bin grm.N.bin grm.id)
    if(NOT EXISTS "${GCTA_INSTALL_TEST_WORK}/smoke.${suffix}")
        message(FATAL_ERROR "Missing installed-run output: smoke.${suffix}")
    endif()
endforeach()
message(STATUS "Installed GCTA ran without LD_LIBRARY_PATH (no static archives under lib)")
if(APPLE)
    # The run above only proves that the tree works where it was built: the
    # executable still names its Homebrew dylibs by absolute path. Making the
    # tree portable is the work of scripts/mac/build.sh, which is not run
    # here.
    message(STATUS "On macOS the installed tree is not self-contained; scripts/mac/build.sh bundles the dylibs into the package")
endif()
