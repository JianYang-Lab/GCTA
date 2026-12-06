# Installation and RPATH rules, per platform. Included from the root
# CMakeLists.txt last; the rules and destination layout are unchanged. The
# installed library set is the registered module list (all module archives
# plus the seven legacy per-source targets; the linalg layer is not installed,
# matching the former GCTA_LIBS scope). Stage 4 will narrow this list.

get_property(GCTA_LIBS GLOBAL PROPERTY GCTA_MODULE_TARGETS)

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
