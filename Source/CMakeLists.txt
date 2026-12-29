# Each library has only headers.
foreach (library IN ITEMS cx_math cx_options cx_matrix)
    add_library(${library} INTERFACE)
    add_library(cx_matrix::${library} ALIAS ${library})
    target_include_directories(${library} INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/${library})
    target_compile_features(${library} INTERFACE cxx_std_17)
endforeach ()

target_link_libraries(cx_matrix INTERFACE cx_math cx_options)
