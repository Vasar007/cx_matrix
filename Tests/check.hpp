#pragma once

#include <iostream>


// The number of failed checks. Return it from main, thus a failure stops the test run.
inline int failures = 0;

inline void check(const bool condition, const char* name)
{
    if (!condition)
    {
        std::cerr << "FAILED: " << name << '\n';
        ++failures;
    }
}
