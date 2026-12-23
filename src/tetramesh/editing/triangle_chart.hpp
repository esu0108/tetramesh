#pragma once
// The plane of a triangle ABC as A + t (B - A) + s (C - A).

#include "tetramesh/editing/vectors.hpp"

#include <algorithm>
#include <limits>

namespace tetramesh::editing
{
    struct triangle_parameters
    {
        double t = 0;
        double s = 0;
    };

    struct triangle_chart
    {
        vec origin{}, e1{}, e2{};
        double g11 = 0, g12 = 0, g22 = 0, det = 0;

        triangle_chart() = default;
        triangle_chart( const vec& a, const vec& b, const vec& c )
            : origin( a ), e1( sub( b, a ) ), e2( sub( c, a ) ), g11( dot( e1, e1 ) ), g12( dot( e1, e2 ) ),
              g22( dot( e2, e2 ) ), det( g11 * g22 - g12 * g12 )
        {
        }

        /// NaN if the triangle is degenerate.
        [[nodiscard]] triangle_parameters project( const vec& p ) const
        {
            if ( det == 0 )
            {
                constexpr double nan = std::numeric_limits<double>::quiet_NaN();
                return { nan, nan };
            }
            const vec d = sub( p, origin );
            const double b1 = dot( d, e1 ), b2 = dot( d, e2 );
            return { ( b1 * g22 - b2 * g12 ) / det, ( g11 * b2 - g12 * b1 ) / det };
        }
        [[nodiscard]] vec position( const triangle_parameters& p ) const
        {
            return add( origin, add( scale( e1, p.t ), scale( e2, p.s ) ) );
        }
    };

    /// If they are outside only by rounding; else false and no change.
    inline bool pull_inside( triangle_parameters& p )
    {
        constexpr double eps = 1e-9;
        if ( !( p.t > -eps && p.s > -eps && p.t + p.s < 1 + eps ) ) return false;
        p.t = std::max( p.t, 0.0 );
        p.s = std::max( p.s, 0.0 );
        if ( const double sum = p.t + p.s; sum > 1 )
        {
            p.t /= sum;
            p.s /= sum;
        }
        return true;
    }
} // namespace tetramesh::editing
