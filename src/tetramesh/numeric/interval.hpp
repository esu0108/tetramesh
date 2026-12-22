#pragma once
// Intervals that enclose the exact result: every rounded bound is moved outward by one
// ulp. Bounds known to be exact are not moved, which also keeps zeros from becoming slow
// subnormal numbers: a sum that rounds to zero, and a product with a factor zero. Check
// is_finite() before trusting a sign.

#include "tetramesh/numeric/eft.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

namespace tetramesh::numeric
{
    /// Unchanged for +inf and NaN.
    [[nodiscard]] inline double next_up( double x ) noexcept
    {
        if ( std::isnan( x ) || x == std::numeric_limits<double>::infinity() ) return x;
        if ( x == 0.0 ) return std::numeric_limits<double>::denorm_min();
        auto bits = std::bit_cast<std::uint64_t>( x );
        if ( x > 0.0 )
        {
            ++bits;
        }
        else
        {
            --bits;
        }
        return std::bit_cast<double>( bits );
    }

    /// Unchanged for -inf and NaN.
    [[nodiscard]] inline double next_down( double x ) noexcept
    {
        return -next_up( -x );
    }

    struct interval
    {
        double lo;
        double hi;

        [[nodiscard]] static constexpr interval point( double x ) noexcept { return { x, x }; }

        [[nodiscard]] bool is_finite() const noexcept { return std::isfinite( lo ) && std::isfinite( hi ); }
        /// 0 if the sign is not certain or the interval is not finite.
        [[nodiscard]] int certain_sign() const noexcept
        {
            if ( !is_finite() ) return 0;
            if ( lo > 0.0 ) return 1;
            if ( hi < 0.0 ) return -1;
            return 0;
        }
    };

    namespace detail
    {
        // A sum that is zero is exact.
        [[nodiscard]] inline double sum_down( double x ) noexcept
        {
            return x == 0.0 ? 0.0 : next_down( x );
        }
        [[nodiscard]] inline double sum_up( double x ) noexcept
        {
            return x == 0.0 ? 0.0 : next_up( x );
        }
        [[nodiscard]] inline double product_down( double p, double x, double y ) noexcept
        {
            return ( x == 0.0 || y == 0.0 ) ? 0.0 : next_down( p );
        }
        [[nodiscard]] inline double product_up( double p, double x, double y ) noexcept
        {
            return ( x == 0.0 || y == 0.0 ) ? 0.0 : next_up( p );
        }
    } // namespace detail

    [[nodiscard]] inline interval operator+( interval a, interval b ) noexcept
    {
        return { detail::sum_down( a.lo + b.lo ), detail::sum_up( a.hi + b.hi ) };
    }

    [[nodiscard]] inline interval operator-( interval a, interval b ) noexcept
    {
        return { detail::sum_down( a.lo - b.hi ), detail::sum_up( a.hi - b.lo ) };
    }

    [[nodiscard]] inline interval operator*( interval a, interval b ) noexcept
    {
        const double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
        if ( std::isnan( p1 ) || std::isnan( p2 ) || std::isnan( p3 ) || std::isnan( p4 ) )
        {
            constexpr double inf = std::numeric_limits<double>::infinity();
            return { -inf, inf };
        }
        // Before min and max, so that exact zeros stay exact.
        const double l1 = detail::product_down( p1, a.lo, b.lo ), u1 = detail::product_up( p1, a.lo, b.lo );
        const double l2 = detail::product_down( p2, a.lo, b.hi ), u2 = detail::product_up( p2, a.lo, b.hi );
        const double l3 = detail::product_down( p3, a.hi, b.lo ), u3 = detail::product_up( p3, a.hi, b.lo );
        const double l4 = detail::product_down( p4, a.hi, b.hi ), u4 = detail::product_up( p4, a.hi, b.hi );
        return { std::min( std::min( l1, l2 ), std::min( l3, l4 ) ),
                 std::max( std::max( u1, u2 ), std::max( u3, u4 ) ) };
    }

    /// Encloses x - y.
    [[nodiscard]] inline interval difference( double x, double y ) noexcept
    {
        double d = 0.0, err = 0.0;
        two_diff( x, y, d, err );
        if ( err > 0.0 ) return { d, next_up( d ) };
        if ( err < 0.0 ) return { next_down( d ), d };
        return interval::point( d ); // exact, or not finite
    }

    /// Never negative.
    [[nodiscard]] inline interval square( interval a ) noexcept
    {
        if ( std::isnan( a.lo ) || std::isnan( a.hi ) )
        {
            constexpr double inf = std::numeric_limits<double>::infinity();
            return { -inf, inf };
        }
        const double l = std::fabs( a.lo ), h = std::fabs( a.hi );
        const double big = std::max( l, h );
        const double small = ( a.lo <= 0.0 && a.hi >= 0.0 ) ? 0.0 : std::min( l, h );
        const double lo = small * small;
        return { lo == 0.0 ? 0.0 : next_down( lo ), detail::product_up( big * big, big, big ) };
    }
} // namespace tetramesh::numeric
