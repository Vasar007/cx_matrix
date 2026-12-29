# cx_matrix

[![Tests on master]][ci] [![CodeQL on master]][scan] [![CodeFactor grade]][codefactor]

cx_matrix is a header-only C++17 library for matrix math that the compiler can do.
Multiply matrices, solve a linear system or invert a matrix in a `constexpr` variable. The program then contains only the result.
The same functions also work at run time.

## Solve a system at compile time

Save this program as `main.cpp`.

```cpp
#include <iostream>

#include "cx_matrix.hpp"

int main()
{
    using square = vv::cx_matrix<double, 2, 2>;
    using column = vv::cx_matrix<double, 2, 1>;

    // 2x +  y = 3
    //  x + 3y = 4
    constexpr square a{ 2.0, 1.0,
                        1.0, 3.0 };
    constexpr column b{ 3.0, 4.0 };
    constexpr column solution = square::solve(a, b);

    // The compiler checks the result.
    static_assert(solution == column{ 1.0, 1.0 });

    std::cout << solution;
}
```

Save this file as `CMakeLists.txt` in the same folder. CMake then downloads the library with Git.

```cmake
cmake_minimum_required(VERSION 3.15)
project(app LANGUAGES CXX)

include(FetchContent)
FetchContent_Declare(cx_matrix
    GIT_REPOSITORY https://github.com/Vasar007/cx_matrix.git
    GIT_TAG master
)
FetchContent_MakeAvailable(cx_matrix)

add_executable(app main.cpp)
target_link_libraries(app PRIVATE cx_matrix::cx_matrix)
```

Run `cmake -B build` and `cmake --build build`. Then start `build/app`. With Visual Studio, start `build/Debug/app.exe`. It prints the solution:

```text
[2x1]
1
1
```

You can also [try the library on Compiler Explorer][demo] with no installation. The program there multiplies two matrices.
Without CMake, copy `cx_matrix.hpp`, `cx_math.h` and `cx_algorthms.hpp` from [Source](Source) into one folder of your project.

## What you can compute

- Sums, differences, products, scaling and powers with operators. `^` is the power, so write `(a ^ 3)` in parentheses.
- `solve` for a system with one solution, and `band_solve` for a band matrix. The third argument of `band_solve` is `2k + 1`. Here `k` is the largest distance of a nonzero element from the main diagonal. For a tridiagonal matrix, this is 3.
- `inverse`, `transpose`, `augment`, `gaussian_eliminate` and `row_reduce_from_gaussian`.
- `find_max_element`, `is_empty` and `calculate_elements_sum`.

`solve` and `inverse` take a square matrix. For a singular one, they throw `std::domain_error`. In a `constexpr` variable, the build stops instead.
The functions for linear systems need floating-point elements. `solve` and `inverse` treat a pivot below 1e-10 as zero, so they fit `double` matrices with elements near 1.
`band_solve` never exchanges rows. It rejects an exact zero as a pivot, although the system can have a solution. Then use `solve`.
A rounding error can hide the zero, and then the result of `band_solve` is wrong with no error.
For `float` and other scales, read the [known limits][limits] first.

The picture shows the generated code of a product. The program contains only the number 252.

![Compiler Explorer with a matrix product. GCC and Clang reduce the program to the constant 252](Media/proof.jpg)

## Compilers

The [tests][ci] run with the current GCC and Clang on Ubuntu, MSVC on Windows and AppleClang on macOS.
Each compiler builds C++17, C++20 and C++23 with warnings as errors. Older compilers can work, but no test covers them.

A large constant expression can reach the step limit of the compiler. Then raise it:

| Compiler | Option |
| --- | --- |
| GCC | `-fconstexpr-ops-limit=1000000000` |
| Clang and AppleClang | `-fconstexpr-steps=1000000000` |
| MSVC | `/constexpr:steps1000000000` |

## Guides

- [Install the CMake package, build and test the source](Docs/cx_matrix%20-%20Build%20and%20Test.md)
- [Report a problem or suggest an idea][issues]

## License and credits

[![Apache License 2.0][license-badge]](LICENSE)

The talk ["constexpr ALL the things!"][talk] by Ben Deane and Jason Turner inspired this library.
`cx_math.h` is the work of [Ben Deane][constexpr] and uses the MIT license. The header contains the text.
The random generator in `cx_random.hpp` follows an [episode of C++ Weekly][random] by Jason Turner.

[tests on master]: https://github.com/Vasar007/cx_matrix/actions/workflows/tests.yml/badge.svg?branch=master
[ci]: https://github.com/Vasar007/cx_matrix/actions/workflows/tests.yml?query=branch%3Amaster
[codeql on master]: https://github.com/Vasar007/cx_matrix/actions/workflows/codeql.yml/badge.svg?branch=master
[scan]: https://github.com/Vasar007/cx_matrix/actions/workflows/codeql.yml?query=branch%3Amaster
[codefactor grade]: https://www.codefactor.io/repository/github/vasar007/cx_matrix/badge
[codefactor]: https://www.codefactor.io/repository/github/vasar007/cx_matrix
[demo]: https://godbolt.org/z/GvWqKzMdM
[limits]: https://github.com/Vasar007/cx_matrix/issues/33
[issues]: https://github.com/Vasar007/cx_matrix/issues
[license-badge]: https://img.shields.io/github/license/Vasar007/cx_matrix
[talk]: https://www.youtube.com/watch?v=HMB9oXFobJc
[constexpr]: https://github.com/elbeno/constexpr
[random]: https://www.youtube.com/watch?v=rpn_5Mrrxf8
