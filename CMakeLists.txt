cmake_minimum_required(VERSION 3.15)
project(cx_matrix LANGUAGES CXX)

add_subdirectory(Source)

# A project that adds this one with add_subdirectory gets only the library.
if (CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    if (NOT CMAKE_CXX_STANDARD)
        set(CMAKE_CXX_STANDARD 17)
    endif ()
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)

    include(CTest)
    if (BUILD_TESTING)
        add_subdirectory(Tests)
    endif ()
endif ()
