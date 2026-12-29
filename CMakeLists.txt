cmake_minimum_required(VERSION 3.15)
project(cx_matrix LANGUAGES CXX)

# A project that adds this one with add_subdirectory gets only the library.
if (CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(CX_MATRIX_TOP_LEVEL ON)
else ()
    set(CX_MATRIX_TOP_LEVEL OFF)
endif ()

option(CX_MATRIX_INSTALL "Install the headers and the CMake package" ${CX_MATRIX_TOP_LEVEL})
add_subdirectory(Source)

if (CX_MATRIX_TOP_LEVEL)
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
