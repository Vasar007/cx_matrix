// Compares each function with the standard library, and proves that it works at compile time.

#include "cx_math.h"

#include <cmath>

#include "check.hpp"


namespace
{

void check_near(const double actual, const double expected, const char* name)
{
    check(std::abs(actual - expected) <= 1e-9 * (1.0 + std::abs(expected)), name);
}

} // namespace


#define CHECK_MATH(function, ...)                                                   \
    do                                                                              \
    {                                                                               \
        constexpr double actual = cx::function(__VA_ARGS__);                        \
        check_near(actual, std::function(__VA_ARGS__), #function "(" #__VA_ARGS__ ")"); \
    } while (false)


int main()
{
    CHECK_MATH(abs, -2.5);
    CHECK_MATH(fabs, -2.5);
    CHECK_MATH(sqrt, 2.0);
    CHECK_MATH(cbrt, 27.5);
    CHECK_MATH(hypot, 3.0, 4.5);
    CHECK_MATH(exp, 1.5);
    CHECK_MATH(sin, 0.7);
    CHECK_MATH(cos, 0.7);
    CHECK_MATH(tan, 0.7);
    CHECK_MATH(asin, 0.4);
    CHECK_MATH(asin, 1.0);
    CHECK_MATH(asin, -1.0);
    CHECK_MATH(acos, 0.4);
    CHECK_MATH(atan, 0.4);
    CHECK_MATH(floor, -2.5);
    CHECK_MATH(ceil, -2.5);
    CHECK_MATH(trunc, -2.5);
    CHECK_MATH(round, 2.5);
    CHECK_MATH(fmod, 7.5, 2.0);
    CHECK_MATH(remainder, 7.5, 2.0);
    CHECK_MATH(fmax, 1.0, 2.0);
    CHECK_MATH(fmin, 1.0, 2.0);
    CHECK_MATH(fdim, 3.0, 1.0);
    CHECK_MATH(log, 5.0);
    CHECK_MATH(log, 0.01);
    CHECK_MATH(log, 5000.0);
    CHECK_MATH(log10, 5.0);
    CHECK_MATH(log2, 5.0);
    CHECK_MATH(sinh, 0.5);
    CHECK_MATH(cosh, 0.5);
    CHECK_MATH(tanh, 0.5);
    CHECK_MATH(asinh, 0.5);
    CHECK_MATH(acosh, 1.5);
    CHECK_MATH(atanh, 0.5);
    CHECK_MATH(pow, 2.0, 0.5);
    CHECK_MATH(erf, 0.5);

    // This atan2 takes x first, and std::atan2 takes y first.
    constexpr double angle = cx::atan2(-2.0, 1.0);
    check_near(angle, std::atan2(1.0, -2.0), "atan2");
    return failures;
}
