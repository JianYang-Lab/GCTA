# Installation and RPATH rules, per platform. Included from the root
# CMakeLists.txt last. Runtime-only contract: gcta64 plus the platform
# runtime libraries and resources are installed. The static archives
# (dcdflib and the GCTA_MODULE_TARGETS modules) stay build-only, so every
# install(TARGETS) names RUNTIME, which cannot pull an archive.

# Installation
if(LINUX)
    set_target_properties(gcta64 PROPERTIES
        INSTALL_RPATH "$ORIGIN/../lib"
        INSTALL_RPATH_USE_LINK_PATH TRUE)

    # Target
    install(TARGETS gcta64
        RUNTIME DESTINATION bin)

    # Packaging scripts copy runtime libraries into this directory by hand
    # (scripts/hpc/build.sh), so it must exist even though CMake installs
    # nothing into it.
    install(DIRECTORY DESTINATION lib)

    # Resource
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.desktop
        DESTINATION share/applications)
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.png
        DESTINATION share/icons/hicolor/256x256/apps)
    install(FILES ${CMAKE_SOURCE_DIR}/resources/gcta64.svg
        DESTINATION share/icons/hicolor/scalable/apps)
elseif(WIN32)
    install(TARGETS gcta64 RUNTIME DESTINATION bin)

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
    # No install rpath: the executable has none to change, because its
    # Homebrew dependencies are linked by absolute path, and
    # scripts/mac/build.sh rewrites them to @executable_path paths inside
    # the package.
    install(TARGETS gcta64
        RUNTIME DESTINATION bin)

    # dylibbundler (scripts/mac/build.sh) fills this directory with the
    # bundled dylibs, so it must exist even though CMake installs nothing
    # into it.
    install(DIRECTORY DESTINATION lib)
endif()
