#pragma once
// sin and cos with the same result on every platform, unlike the C library. Accurate to a
// few ulps.

#include <cmath>
#include <utility>

namespace tetramesh::test
{
    /// { sin, cos } of 2 pi t.
    inline std::pair<double, double> sin_cos_turns( double t )
    {
        const double q = std::nearbyint( 4.0 * t ); // nearest quarter turn
        const double r = t - 0.25 * q;              // |r| <= 1/8
        const double x = r * 6.283185307179586;     // 2 pi r
        const double x2 = x * x;
        // Taylor series, with std::fma so that the compiler cannot change the result.
        double s = 1.0 / 1307674368000.0; // 1/15!
        s = std::fma( s, -x2, 1.0 / 6227020800.0 );
        s = std::fma( s, -x2, 1.0 / 39916800.0 );
        s = std::fma( s, -x2, 1.0 / 362880.0 );
        s = std::fma( s, -x2, 1.0 / 5040.0 );
        s = std::fma( s, -x2, 1.0 / 120.0 );
        s = std::fma( s, -x2, 1.0 / 6.0 );
        s = std::fma( s, -x2, 1.0 );
        const double sn = s * x;
        double c = 1.0 / 20922789888000.0; // 1/16!
        c = std::fma( c, -x2, 1.0 / 87178291200.0 );
        c = std::fma( c, -x2, 1.0 / 479001600.0 );
        c = std::fma( c, -x2, 1.0 / 3628800.0 );
        c = std::fma( c, -x2, 1.0 / 40320.0 );
        c = std::fma( c, -x2, 1.0 / 720.0 );
        c = std::fma( c, -x2, 1.0 / 24.0 );
        c = std::fma( c, -x2, 0.5 );
        const double cs = std::fma( c, -x2, 1.0 );
        // q quarter turns
        switch ( static_cast<int>( q ) & 3 )
        {
        case 0:
            return { sn, cs };
        case 1:
            return { cs, -sn };
        case 2:
            return { -sn, -cs };
        default:
            return { -cs, sn };
        }
    }
} // namespace tetramesh::test
