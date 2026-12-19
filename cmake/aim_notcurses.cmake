# cmake/aim_notcurses.cmake — Optional Rich-Terminal Notcurses UI Dependency
# Copyright (C) 2026 Eric C. Brown

option(AIM_ENABLE_NOTCURSES "Enable optional Notcurses rich terminal UI in aim CLI" OFF)
option(AIM_FETCH_NOTCURSES "Download and build Notcurses from source via CMake ExternalProject when absent" OFF)

if(AIM_ENABLE_NOTCURSES)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(AIM_NOTCURSES QUIET IMPORTED_TARGET notcurses)
    endif()
    if(AIM_NOTCURSES_FOUND)
        message(STATUS "AIM Notcurses UI: enabled (${AIM_NOTCURSES_LIBRARIES})")
        set(AIM_NOTCURSES_LIBRARIES PkgConfig::AIM_NOTCURSES)
        set(AIM_HAVE_NOTCURSES 1)
    elseif(AIM_FETCH_NOTCURSES)
        include(ExternalProject)
        set(AIM_NC_PREFIX "${CMAKE_CURRENT_BINARY_DIR}/_deps/notcurses")
        ExternalProject_Add(aim_notcurses_ext
            GIT_REPOSITORY "https://github.com/dankamongmen/notcurses.git"
            GIT_TAG "v3.0.11"
            GIT_SHALLOW TRUE
            PREFIX "${AIM_NC_PREFIX}"
            CMAKE_ARGS
                -DCMAKE_INSTALL_PREFIX=${AIM_NC_PREFIX}/install
                -DCMAKE_BUILD_TYPE=Release
                -DCMAKE_INSTALL_LIBDIR=lib
                -DUSE_STATIC=ON
                -DUSE_CXX=OFF
                -DUSE_DOC=OFF
                -DUSE_POC=OFF
                -DUSE_MULTIMEDIA=none
                -DUSE_QRCODEGEN=OFF
                -DBUILD_EXECUTABLES=OFF
                -DBUILD_TESTING=OFF
            BUILD_COMMAND "${CMAKE_COMMAND}" --build <BINARY_DIR> --target install
            INSTALL_COMMAND ""
            BUILD_BYPRODUCTS "${AIM_NC_PREFIX}/install/lib/libnotcurses.a"
                             "${AIM_NC_PREFIX}/install/lib/libnotcurses-core.a"
        )
        set(AIM_NOTCURSES_INCLUDE_DIRS "${AIM_NC_PREFIX}/install/include")
        set(AIM_NOTCURSES_LIBRARIES "${AIM_NC_PREFIX}/install/lib/libnotcurses.a" "${AIM_NC_PREFIX}/install/lib/libnotcurses-core.a")
        set(AIM_HAVE_NOTCURSES 1)
        message(STATUS "AIM Notcurses UI: ExternalProject from source (${AIM_NC_PREFIX})")
    else()
        message(STATUS "AIM Notcurses UI: requested but notcurses not found (pass -DAIM_FETCH_NOTCURSES=ON to build from source); falling back to UTF-8/ANSI/ASCII renderer")
        set(AIM_HAVE_NOTCURSES 0)
    endif()
else()
    set(AIM_HAVE_NOTCURSES 0)
endif()
