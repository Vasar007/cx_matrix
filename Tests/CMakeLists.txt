foreach (test IN ITEMS cx_matrix_tests cx_math_tests cx_options_tests)
    add_executable(${test} ${test}.cpp)
    target_link_libraries(${test} PRIVATE cx_matrix::cx_matrix)
    if (MSVC)
        target_compile_options(${test} PRIVATE /W4 /permissive-)
    else ()
        target_compile_options(${test} PRIVATE -Wall -Wextra -pedantic)
    endif ()
    add_test(NAME ${test} COMMAND ${test})
endforeach ()

# The examples of the guides are separate projects.
function (add_example_test name guide)
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
        -DSOURCE_DIR=${PROJECT_SOURCE_DIR}
        -DGUIDE=${PROJECT_SOURCE_DIR}/${guide}
        -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${name}
        -DGENERATOR=${CMAKE_GENERATOR}
        -DMAKE_PROGRAM=${CMAKE_MAKE_PROGRAM}
        -DCOMPILER=${CMAKE_CXX_COMPILER}
        -DSTANDARD=${CMAKE_CXX_STANDARD}
        -DCONFIG=$<CONFIG>
        ${ARGN}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/example_test.cmake
    )
endfunction ()

add_example_test(readme_example README.md)
add_example_test(package_example "Docs/cx_matrix - Build and Test.md" -DPACKAGE=ON)
