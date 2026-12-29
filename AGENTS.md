# cx_matrix

cx_matrix is a header-only C++17 library for matrix math at compile time.

- `Source/cx_matrix/cx_matrix.hpp` is the library. It includes `cx_math.h` and `cx_algorthms.hpp`. Keep these file names, because users include them.
- `Source/cx_math/cx_math.h` comes from [elbeno/constexpr](https://github.com/elbeno/constexpr). Keep its license text and its style, and change only what a compiler needs.
- Keep C++17, and keep each public function usable in a constant expression.
- Build without warnings on GCC, Clang, AppleClang and MSVC. CI treats warnings as errors.
- If the compiler can compute a check, put it into a `static_assert` in `Tests`. Else use `check` from `Tests/check.hpp`. Add no test framework.
- CI builds the C++ and CMake blocks of the README and of the guide. Keep them complete.
- See [Build and Test](Docs/cx_matrix%20-%20Build%20and%20Test.md) for the commands.
- Open an issue first. Start a branch from `master`, and open a pull request to `master`.
