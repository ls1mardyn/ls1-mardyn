# cmake module for adding ALL

option(ENABLE_ALLLBL "Enable ALL load balancing library" OFF)
if(ENABLE_ALLLBL)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DENABLE_ALLLBL")
    message(STATUS "ALL load balancing library support enabled.")

    # Enable ExternalProject CMake module
    include(FetchContent)

    option(ALLLBL_USE_BUNDLED "Use bundled version of ALL load balancing library" ON)
    if(ALLLBL_USE_BUNDLED)
        FetchContent_Declare(
                allfetch
                URL ${MarDyn_SOURCE_DIR}/libs/ALL_v0.9.4.zip
                URL_HASH SHA256=0ed697e547a618585900f90e760d15b46b9af775c1de944422e512e5435ab18f
                DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        )
    else()
        # Select https (default) or ssh path.
        set(ALLRepoPath https://gitlab.jsc.fz-juelich.de/SLMS/loadbalancing.git)
        if (GIT_SUBMODULES_SSH)
            set(ALLRepoPath git@gitlab.jsc.fz-juelich.de:SLMS/loadbalancing.git)
        endif ()

        set(ALL_TAG v0.9.4 CACHE STRING "ALL Git tag or commit id to use")

        FetchContent_Declare(
                allfetch
                GIT_REPOSITORY ${ALLRepoPath}
                GIT_TAG ${ALL_TAG}
        )
    endif()

    # Get ALL source and binary directories from CMake project
    FetchContent_GetProperties(allfetch)

    if (NOT allfetch_POPULATED)
        FetchContent_Populate(allfetch)
        add_subdirectory(${allfetch_SOURCE_DIR} ${allfetch_BINARY_DIR} EXCLUDE_FROM_ALL)
    endif ()
    set(ALL_LIB "ALL")
else()
    message(STATUS "ALL load balancing library support disabled")
    set(ALL_LIB "")
endif()
