# Build and test cx_matrix

You need a compiler with C++17 and CMake 3.24 or newer for the commands of this guide.
A project that only uses the library can have CMake 3.15.

- [Run the tests](#run-the-tests)
- [Install the CMake package](#install-the-cmake-package)
- [Propose a change](#propose-a-change)

## Run the tests

Run these commands in the root of the repository.

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure --no-tests=error
```

Most checks are in `static_assert`, so a wrong result already stops the build.
Two tests build the example of the [README](../README.md) as a separate project, and compare its output. One uses the source folder, and one uses the installed package.

To test another standard with the rules of CI, add these options to the first command:

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=23 -DCMAKE_COMPILE_WARNING_AS_ERROR=ON
```

## Install the CMake package

Choose a folder for the package.

```sh
cmake -B build -DBUILD_TESTING=OFF
cmake --install build --prefix ../cx_matrix-package
```

Then use it in the `CMakeLists.txt` of your project.

```cmake
cmake_minimum_required(VERSION 3.15)
project(app LANGUAGES CXX)

find_package(cx_matrix REQUIRED)

add_executable(app main.cpp)
target_link_libraries(app PRIVATE cx_matrix::cx_matrix)
```

If CMake does not find the package, set `CMAKE_PREFIX_PATH` to the absolute path of its folder.
A project that adds the library with `add_subdirectory` does not install it. To change that, set `CX_MATRIX_INSTALL` to `ON`.

## Propose a change

Open an issue first. Start a branch from `master`, and open a pull request to `master`.
The [workflow](../.github/workflows/tests.yml) runs the tests with GCC, Clang, MSVC and AppleClang.
