// Tests for the loop and the random generator. No other header includes them.

#include "cx_loops.hpp"
#include "cx_random.hpp"

#include "check.hpp"


namespace
{

// Each index is a constant, thus it can be a template argument.
constexpr std::size_t sum_of_indices()
{
    std::size_t sum = 0;
    vv::cx_loops::static_for<4>([&sum](const auto index)
    {
        sum += std::integral_constant<std::size_t, index>::value;
    });
    return sum;
}

// The last index is the argument of static_for.
static_assert(sum_of_indices() == 0 + 1 + 2 + 3 + 4);


constexpr std::uint64_t random_number(const std::uint64_t increment, const int position)
{
    vv::cx_random::PCG<> generator{ { 42u, increment } };
    for (int i = 0; i < position; ++i)
    {
        generator();
    }
    return generator();
}

// The same seed gives the same numbers in each version of the library.
static_assert(random_number(7u, 3) == 7245125711766u);
static_assert(random_number(7u, 3) != random_number(7u, 4));
static_assert(random_number(7u, 3) != random_number(9u, 3));

// The seed is the time of the build.
constexpr auto from_build_time = vv::cx_random::get_random(10);

} // namespace


int main()
{
    check(vv::cx_random::get_random(10) == from_build_time,
          "a build gives one number for one position");
    return failures;
}
