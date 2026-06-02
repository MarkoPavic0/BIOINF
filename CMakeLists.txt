cmake_minimum_required(VERSION 3.14)
project(mapper VERSION 0.1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

find_package(ZLIB 1.2.8 QUIET)
if(NOT ZLIB_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        zlib
        GIT_REPOSITORY https://github.com/madler/zlib
        GIT_TAG v1.3.1)
    set(ZLIB_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(zlib)
    if(TARGET zlibstatic AND NOT TARGET ZLIB::ZLIB)
        add_library(ZLIB::ZLIB ALIAS zlibstatic)
    elseif(TARGET zlib AND NOT TARGET ZLIB::ZLIB)
        add_library(ZLIB::ZLIB ALIAS zlib)
    endif()
    set(ZLIB_FOUND TRUE)
endif()

add_subdirectory(bioparser)

if(TARGET ZLIB::ZLIB)
    target_link_libraries(bioparser INTERFACE ZLIB::ZLIB)
    if(DEFINED zlib_SOURCE_DIR)
        target_include_directories(bioparser INTERFACE
            $<BUILD_INTERFACE:${zlib_SOURCE_DIR}>
            $<BUILD_INTERFACE:${zlib_BINARY_DIR}>)
    endif()
endif()
add_subdirectory(utils)
add_subdirectory(alignment)
add_subdirectory(minimizers)
add_subdirectory(mapper)
