include(GNUInstallDirs)
set(CX_MATRIX_INCLUDE_DIR ${CMAKE_INSTALL_INCLUDEDIR}/cx_matrix)

# Each library has only headers. The installed package puts all of them into one folder.
foreach (library IN ITEMS cx_math cx_options cx_matrix)
    add_library(${library} INTERFACE)
    add_library(cx_matrix::${library} ALIAS ${library})
    target_include_directories(${library} INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/${library}>
        $<INSTALL_INTERFACE:${CX_MATRIX_INCLUDE_DIR}>
    )
    target_compile_features(${library} INTERFACE cxx_std_17)
    if (CX_MATRIX_INSTALL)
        install(DIRECTORY ${library}/ DESTINATION ${CX_MATRIX_INCLUDE_DIR})
    endif ()
endforeach ()

target_link_libraries(cx_matrix INTERFACE cx_math cx_options)

if (CX_MATRIX_INSTALL)
    install(TARGETS cx_math cx_options cx_matrix EXPORT cx_matrix)
    install(EXPORT cx_matrix
        NAMESPACE cx_matrix::
        FILE cx_matrix-config.cmake
        DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/cx_matrix
    )
endif ()
