// Compile-time checks are in static_assert, thus a successful build is already a part of the test.

#include "cx_matrix.hpp"

#include <limits>
#include <sstream>

#include "check.hpp"


namespace
{

template <std::size_t Rows, std::size_t Columns>
using matrix = vv::cx_matrix<double, Rows, Columns>;

template <std::size_t Rows, std::size_t Columns>
using int_matrix = vv::cx_matrix<int, Rows, Columns>;

constexpr matrix<2, 2> square{ 2.0, 1.0,
                               1.0, 3.0 };
constexpr matrix<2, 3> wide{ 1.0, 2.0, 3.0,
                             4.0, 5.0, 6.0 };
constexpr matrix<2, 1> right_side{ 3.0, 5.0 };
constexpr auto identity = matrix<2, 2>::create_identity();


// Comparison.
static_assert(square == square);
static_assert(!(square == identity));
static_assert(square != identity);
static_assert(!(square != square));
// Only the last element differs.
static_assert(square != matrix<2, 2>{ 2.0, 1.0, 1.0, 4.0 });


// Creation.
static_assert(matrix<2, 2>(7.0) == matrix<2, 2>{ 7.0, 7.0, 7.0, 7.0 });
static_assert(matrix<2, 2>{ 1.0, 2.0, 3.0 } == matrix<2, 2>{ 1.0, 2.0, 3.0, 0.0 });
static_assert(int_matrix<1, 2>{ 1, 2, 3 } == int_matrix<1, 2>{ 1, 2 });
static_assert(identity == matrix<2, 2>{ 1.0, 0.0, 0.0, 1.0 });


// Access.
static_assert(wide.get_rows_number() == 2 && wide.get_columns_number() == 3);
static_assert(wide.size() == std::pair<std::size_t, std::size_t>(2, 3));
static_assert(wide.at(1, 0) == 4.0 && wide.at(1)[2] == 6.0 && wide[0][1] == 2.0);
static_assert(wide.begin()->at(0) == 1.0 && wide.rbegin()->at(0) == 4.0);

constexpr double sum_rows(const matrix<2, 3>& mat)
{
    double sum = 0.0;
    for (const auto& row : mat)
    {
        for (const double elem : row)
        {
            sum += elem;
        }
    }
    return sum;
}

static_assert(sum_rows(wide) == 21.0);
static_assert(wide.calculate_elements_sum() == 21.0);


// Arithmetic.
static_assert(square + square == matrix<2, 2>{ 4.0, 2.0, 2.0, 6.0 });
static_assert(square - identity == matrix<2, 2>{ 1.0, 1.0, 1.0, 2.0 });
static_assert(-square == matrix<2, 2>{ -2.0, -1.0, -1.0, -3.0 });
static_assert(square * 2.0 == matrix<2, 2>{ 4.0, 2.0, 2.0, 6.0 });
static_assert(2.0 * square == square * 2.0);
static_assert(square / 2.0 == matrix<2, 2>{ 1.0, 0.5, 0.5, 1.5 });
static_assert(square * wide == matrix<2, 3>{ 6.0, 9.0, 12.0, 13.0, 17.0, 21.0 });
static_assert((square ^ 0) == identity);
static_assert((square ^ 1) == square);
static_assert((square ^ 6) == square * square * square * square * square * square);
static_assert((square ^ 7) == square * square * square * square * square * square * square);


// Shape and order.
static_assert(wide.transpose() == matrix<3, 2>{ 1.0, 4.0, 2.0, 5.0, 3.0, 6.0 });

// Both orders, because a wrong offset fails in a different way for each of them.
static_assert(matrix<2, 2>::augment(square, right_side)
              == matrix<2, 3>{ 2.0, 1.0, 3.0, 1.0, 3.0, 5.0 });
static_assert(matrix<2, 2>::augment(right_side, square)
              == matrix<2, 3>{ 3.0, 2.0, 1.0, 5.0, 1.0, 3.0 });

constexpr matrix<2, 3> with_swapped_rows(matrix<2, 3> mat, const std::size_t first,
                                         const std::size_t second)
{
    mat.swap_rows(first, second);
    return mat;
}

constexpr matrix<2, 3> with_swapped_columns(matrix<2, 3> mat, const std::size_t first,
                                            const std::size_t second)
{
    mat.swap_columns(first, second);
    return mat;
}

static_assert(with_swapped_rows(wide, 0, 1) == matrix<2, 3>{ 4.0, 5.0, 6.0, 1.0, 2.0, 3.0 });
static_assert(with_swapped_rows(wide, 0, 2) == wide);
static_assert(with_swapped_columns(wide, 0, 2)
              == matrix<2, 3>{ 3.0, 2.0, 1.0, 6.0, 5.0, 4.0 });
static_assert(with_swapped_columns(wide, 0, 3) == wide);

constexpr matrix<2, 2> filled(matrix<2, 2> mat, const double value)
{
    mat.fill(value);
    return mat;
}

static_assert(filled(square, 5.0) == matrix<2, 2>(5.0));


// Search. A matrix is empty when no element differs from zero.
static_assert(matrix<2, 2>{}.is_empty());
static_assert(matrix<2, 2>(1e-11).is_empty());
static_assert(!matrix<2, 2>(-1.0).is_empty());
static_assert(matrix<2, 2>{ 1.0, 1.0, 1.0, 0.0 }.is_empty(1, 1));
static_assert(int_matrix<2, 2>{}.is_empty());
static_assert(!int_matrix<2, 2>{ 0, 0, 0, -1 }.is_empty());

constexpr std::pair<std::size_t, std::size_t> first_row_end{ 0, 1 };
constexpr std::pair<std::size_t, std::size_t> last{ 1, 1 };

static_assert(matrix<2, 2>{ 1.0, -7.0, 3.0, 4.0 }.find_max_element() == first_row_end);
static_assert(matrix<2, 2>{ 1.0, -7.0, 3.0, 4.0 }.find_max_element(1, 0) == last);
static_assert(int_matrix<2, 2>{ 1, -7, 3, 4 }.find_max_element() == first_row_end);
static_assert(vv::cx_matrix<unsigned, 2, 2>{ 1u, 7u, 3u, 9u }.find_max_element() == last);
static_assert(vv::cx_matrix<short, 2, 2>{ 1, -7, 3, 4 }.find_max_element() == first_row_end);

// The lowest integer has no positive counterpart in its type.
constexpr int lowest = std::numeric_limits<int>::min();
constexpr short lowest_short = std::numeric_limits<short>::min();

static_assert(!int_matrix<1, 1>{ lowest }.is_empty());
static_assert(int_matrix<2, 2>{ 5, lowest, 3, 4 }.find_max_element() == first_row_end);
static_assert(!vv::cx_matrix<short, 1, 1>{ lowest_short }.is_empty());
static_assert(vv::cx_matrix<short, 2, 2>{ 5, lowest_short, 3, 4 }.find_max_element()
              == first_row_end);

// The largest sum of absolute values in one row.
static_assert(matrix<2, 2>{ 1.0, -7.0, 3.0, 4.0 }.calculate_condition_number() == 8.0);


// Linear systems.
template <std::size_t Rows, std::size_t Columns>
constexpr bool is_near(const matrix<Rows, Columns>& lhs, const matrix<Rows, Columns>& rhs)
{
    return (lhs - rhs).is_empty();
}

static_assert(is_near(matrix<2, 2>::solve(square, right_side), matrix<2, 1>{ 0.8, 1.4 }));
static_assert(is_near(square * square.inverse(), identity));
// The first pivot is zero, thus the rows change places.
static_assert(matrix<2, 2>{ 0.0, 2.0, 4.0, 0.0 }.inverse()
              == matrix<2, 2>{ 0.0, 0.25, 0.5, 0.0 });

// The first element is almost zero.
static_assert(is_near(matrix<2, 2>{ 0.1 + 0.2 - 0.3, 1.0, 1.0, 1.0 }.inverse(),
                      matrix<2, 2>{ -1.0, 1.0, 1.0, 0.0 }));
constexpr matrix<2, 2> small_column{ 9e-11, 1.0, 1.5e-10, 1.0 };
static_assert(is_near(small_column * small_column.inverse(), identity));
static_assert(is_near(matrix<1, 1>{ 1e-11 }.inverse() * 1e-11, matrix<1, 1>{ 1.0 }));

// Rows change places only for a zero pivot, and then the largest element is the pivot.
static_assert(matrix<2, 2>::forward_substitution(matrix<2, 2>{ 1.0, 2.0, 4.0, 3.0 },
                                                 right_side).first
              == matrix<2, 2>{ 1.0, 2.0, 0.0, -5.0 });
static_assert(is_near(matrix<3, 3>::solve(matrix<3, 3>{ 0.0, 1.0, 1.0,
                                                        1e-9, 1.0, 0.0,
                                                        1.0, 0.0, 1.0 },
                                          matrix<3, 1>{ 5.0, 2.0 + 1e-9, 4.0 }),
                      matrix<3, 1>{ 1.0, 2.0, 3.0 }));
// A large tolerance does not remove small elements of the solution.
static_assert(matrix<2, 2>::solve(matrix<2, 2>{ 1.0, 2048.0, 1.0, 4096.0 },
                                  matrix<2, 1>{ 0.0, 1.0 }, 1e-3)
              == matrix<2, 1>{ -1.0, 1.0 / 2048.0 });
// A small tolerance does not let a rounding error into the solution.
constexpr double large = 1ull << 40;
static_assert(is_near(matrix<2, 2>::solve(matrix<2, 2>{ 49.0, 49.0 * large, 1.0, large + 0.001 },
                                          matrix<2, 1>{ 49.0, 1.0 }, 0.0),
                      matrix<2, 1>{ 1.0, 0.0 }));
// With a tolerance of zero, only an exact zero is no pivot.
static_assert(matrix<2, 2>::solve(matrix<2, 2>{ 0.0, 1.0, 1.0, 0.0 },
                                  matrix<2, 1>{ 2.0, 1.0 }, 0.0)
              == matrix<2, 1>{ 1.0, 2.0 });

constexpr matrix<3, 3> band{ 2.0, 1.0, 0.0,
                             1.0, 3.0, 1.0,
                             0.0, 1.0, 2.0 };
static_assert(is_near(matrix<3, 3>::band_solve(band, matrix<3, 1>{ 4.0, 10.0, 8.0 }, 3.0),
                      matrix<3, 1>{ 1.0, 2.0, 3.0 }));

// The solution is always (1, 1, 1). The second row has a zero inside the band.
static_assert(is_near(matrix<3, 3>::band_solve(matrix<3, 3>{ 1.0, 1.0, 1.0,
                                                             1.0, 3.0, 0.0,
                                                             0.0, 1.0, 2.0 },
                                               matrix<3, 1>{ 3.0, 4.0, 3.0 }, 5.0),
                      matrix<3, 1>(1.0)));
// The declared band is one element narrower than the upper part of the matrix.
static_assert(is_near(matrix<3, 3>::band_solve(matrix<3, 3>{ 2.0, 1.0, 1.0,
                                                             2.0, 3.0, 1.0,
                                                             0.0, 1.0, 2.0 },
                                               matrix<3, 1>{ 4.0, 6.0, 3.0 }, 3.0),
                      matrix<3, 1>(1.0)));
static_assert(matrix<1, 1>::band_solve(matrix<1, 1>{ 2.0 }, matrix<1, 1>{ 4.0 }, 1.0)
              == matrix<1, 1>{ 2.0 });

static_assert(matrix<2, 3>::dot_product(wide, square, 1) == 17.0);

constexpr matrix<2, 3> system{ 2.0, 4.0, 10.0,
                               1.0, 3.0, 7.0 };
static_assert(system.gaussian_eliminate() == matrix<2, 3>{ 2.0, 4.0, 10.0, 0.0, 1.0, 2.0 });
static_assert(system.gaussian_eliminate().row_reduce_from_gaussian()
              == matrix<2, 3>{ 1.0, 0.0, 1.0, 0.0, 1.0, 2.0 });

// Rows of zeros at the bottom do not hide a pivot.
static_assert(matrix<3, 2>{ 2.0, 4.0, 0.0, 3.0, 0.0, 0.0 }.row_reduce_from_gaussian()
              == matrix<3, 2>{ 1.0, 0.0, 0.0, 1.0, 0.0, 0.0 });
static_assert(matrix<2, 3>{ 0.0, 0.0, 5.0, 0.0, 0.0, 0.0 }.row_reduce_from_gaussian()
              == matrix<2, 3>{ 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 });


template <class Function>
bool throws_domain_error(Function function)
{
    try
    {
        function();
    }
    catch (const std::domain_error&)
    {
        return true;
    }
    return false;
}

void check_errors()
{
    check(throws_domain_error([]
          {
              matrix<2, 2>::band_solve(matrix<2, 2>{ 0.0, 1.0, 1.0, 0.0 }, right_side, 3.0);
          }),
          "band_solve rejects a zero pivot");
    check(throws_domain_error([] { matrix<2, 2>{ 1e-11, 1.0, 1e-12, 1.0 }.inverse(); }),
          "inverse rejects a column of small elements");
    check(throws_domain_error([]
          {
              // The last row is the sum of the other rows. The first element is 2^-34.
              constexpr double small = 1.0 / (1ull << 34);
              matrix<3, 3>{ small, 1.0, 1.0, 1.0, 0.0, 2.0, 1.0 + small, 1.0, 3.0 }.inverse();
          }),
          "inverse rejects a singular matrix with a small first element");

    bool out_of_range = false;
    try
    {
        square.at(2, 0);
    }
    catch (const std::out_of_range&)
    {
        out_of_range = true;
    }
    check(out_of_range, "at rejects a row outside the matrix");

    check(matrix<2, 2>::get_error_matrix().is_error_matrix(), "a NaN matrix is an error matrix");
    check(!square.is_error_matrix(), "an ordinary matrix is not an error matrix");
    // Each row has a NaN and a number.
    auto partial = square;
    partial.at(0, 0) = partial.at(1, 1) = std::numeric_limits<double>::quiet_NaN();
    check(!partial.is_error_matrix(), "a matrix with a number is not an error matrix");
    check(!int_matrix<2, 2>{}.is_error_matrix(), "an integer matrix is not an error matrix");
}

// Goes through all 3x3 matrices with the elements -1, 0 and 1. The determinant tells which of them
// have exactly one solution.
void check_all_small_systems()
{
    const matrix<3, 1> expected{ 1.0, -2.0, 3.0 };
    const auto unit = matrix<3, 3>::create_identity();
    int solved = 0;
    int singular = 0;

    for (int number = 0; number < 19683; ++number)
    {
        matrix<3, 3> mat{};
        int digits = number;
        for (auto& row : mat)
        {
            for (auto& elem : row)
            {
                elem = digits % 3 - 1;
                digits /= 3;
            }
        }

        const auto minor = [&mat](const int first, const int second)
        {
            return mat.at(1, first) * mat.at(2, second) - mat.at(1, second) * mat.at(2, first);
        };
        const double determinant = mat.at(0, 0) * minor(1, 2) - mat.at(0, 1) * minor(0, 2)
                                   + mat.at(0, 2) * minor(0, 1);
        const auto values = mat * expected;

        if (determinant == 0.0)
        {
            singular += throws_domain_error([&] { matrix<3, 3>::solve(mat, values); })
                        && throws_domain_error([&] { mat.inverse(); });
        }
        else
        {
            solved += is_near(matrix<3, 3>::solve(mat, values), expected)
                      && is_near(mat * mat.inverse(), unit);
        }
    }

    check(solved > 0 && singular > 0 && solved + singular == 19683,
          "solve and inverse give the solution or reject a singular matrix");
}

void check_swap()
{
    auto left = square;
    auto right = identity;
    left.swap(right);
    check(left == identity && right == square, "swap exchanges two matrices");
}

void check_raw_data()
{
    auto mat = wide;
    // The elements of a row are next to each other.
    mat.raw_data()[1] = 9.0;
    check(mat.at(0, 1) == 9.0, "raw_data points to the elements");
    mat.data().at(1).at(2) = 8.0;
    check(mat.at(1, 2) == 8.0, "data gives the rows");
}

void check_streams()
{
    std::stringstream stream;
    stream << int_matrix<2, 3>{ 1, 2, 3, 4, 5, 6 };
    check(stream.str() == "[2x3]\n1 2 3 \n4 5 6 \n", "output");

    std::istringstream input("1 2 3 4 5 6");
    int_matrix<2, 3> parsed{};
    input >> parsed;
    check(parsed == int_matrix<2, 3>{ 1, 2, 3, 4, 5, 6 }, "input");
}

void check_rows()
{
    // The operators for one row are in the namespace vv.
    using namespace vv;

    const auto first = wide.at(0);
    const auto second = wide.at(1);
    using row = matrix<2, 3>::row_container;

    check(first + second == row{ 5.0, 7.0, 9.0 }, "row plus row");
    check(second - first == row{ 3.0, 3.0, 3.0 }, "row minus row");
    check(first + 1.0 == row{ 2.0, 3.0, 4.0 }, "row plus value");
    check(1.0 + first == first + 1.0, "value plus row");
    check(first - 1.0 == row{ 0.0, 1.0, 2.0 }, "row minus value");
    check(first * 2.0 == row{ 2.0, 4.0, 6.0 }, "row times value");
    check(2.0 * first == first * 2.0, "value times row");
    check(second / 2.0 == row{ 2.0, 2.5, 3.0 }, "row divided by value");
}

} // namespace


int main()
{
    check_errors();
    check_all_small_systems();
    check_swap();
    check_raw_data();
    check_streams();
    check_rows();
    return failures;
}
