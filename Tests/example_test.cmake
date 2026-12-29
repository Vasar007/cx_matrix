# Builds the README example as a user does, runs it and compares its output with the README.
# SOURCE_DIR is this repository, GUIDE holds the CMakeLists.txt of the example, and WORK_DIR gets all
# files of the test. With PACKAGE, the example uses an installed package and not the source folder.

function (run)
    execute_process(COMMAND ${ARGN} RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE output)
    if (NOT result EQUAL 0)
        message(FATAL_ERROR "Failed with ${result}: ${ARGN}\n${output}")
    endif ()
    set(output "${output}" PARENT_SCOPE)
endfunction ()

# Returns the first code block of the language.
function (read_block file language variable)
    file(READ "${file}" text)
    string(REPLACE "\r\n" "\n" text "${text}")
    set(start_mark "\n```${language}\n")
    string(FIND "${text}" "${start_mark}" start)
    if (start EQUAL -1)
        message(FATAL_ERROR "${file} has no ${language} block.")
    endif ()
    string(LENGTH "${start_mark}" length)
    math(EXPR start "${start} + ${length}")
    string(SUBSTRING "${text}" ${start} -1 text)
    string(FIND "${text}" "\n```" end)
    string(SUBSTRING "${text}" 0 ${end} text)
    set(${variable} "${text}\n" PARENT_SCOPE)
endfunction ()

# A build without a build type gives no configuration.
if (NOT CONFIG)
    set(CONFIG Release)
endif ()

# An old file cannot hide an error.
file(REMOVE_RECURSE "${WORK_DIR}")

set(configure "${CMAKE_COMMAND}" -G "${GENERATOR}" "-DCMAKE_MAKE_PROGRAM=${MAKE_PROGRAM}"
    "-DCMAKE_CXX_COMPILER=${COMPILER}" -DCMAKE_CXX_STANDARD=${STANDARD} -DCMAKE_BUILD_TYPE=${CONFIG}
)

if (PACKAGE)
    run(${configure} -S "${SOURCE_DIR}" -B "${WORK_DIR}/library" -DBUILD_TESTING=OFF)
    run("${CMAKE_COMMAND}" --install "${WORK_DIR}/library" --prefix "${WORK_DIR}/package")
    set(library "-DCMAKE_PREFIX_PATH=${WORK_DIR}/package")
else ()
    # The local source replaces the download.
    set(library "-DFETCHCONTENT_SOURCE_DIR_CX_MATRIX=${SOURCE_DIR}")
endif ()

read_block("${SOURCE_DIR}/README.md" cpp program)
read_block("${GUIDE}" cmake project)
read_block("${SOURCE_DIR}/README.md" text expected)
file(WRITE "${WORK_DIR}/app/main.cpp" "${program}")
file(WRITE "${WORK_DIR}/app/CMakeLists.txt" "${project}")

# The empty generator expression keeps the name of the configuration out of the path.
run(${configure} -S "${WORK_DIR}/app" -B "${WORK_DIR}/build" "${library}"
    "-DCMAKE_RUNTIME_OUTPUT_DIRECTORY=${WORK_DIR}/bin$<0:>"
)
if (PACKAGE)
    # Another installed copy must not replace a broken package.
    file(STRINGS "${WORK_DIR}/build/CMakeCache.txt" found REGEX "^cx_matrix_DIR:")
    string(FIND "${found}" "=${WORK_DIR}/package/" position)
    if (position EQUAL -1)
        message(FATAL_ERROR "The example uses another package: ${found}")
    endif ()
endif ()
run("${CMAKE_COMMAND}" --build "${WORK_DIR}/build" --config ${CONFIG})
run("${WORK_DIR}/bin/app")

# The program prints a space after each element. The README does not show it.
string(REGEX REPLACE "[ \r]+\n" "\n" output "${output}")
if (NOT output STREQUAL expected)
    message(FATAL_ERROR "The README shows:\n${expected}The program prints:\n${output}")
endif ()
