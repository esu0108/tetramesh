#pragma once
// Coplanar problems in 2D. Dropping an axis is exact, and one-to-one on a plane whose
// projection is not degenerate.

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/predicates.hpp"

namespace tetramesh::geometry
{
    [[nodiscard]] inline point2d drop_axis( const point3d& p, int axis ) noexcept
    {
        switch ( axis )
        {
        case 0:
            return { p[ 1 ], p[ 2 ] };
        case 1:
            return { p[ 2 ], p[ 0 ] };
        default:
            return { p[ 0 ], p[ 1 ] };
        }
    }

    /// An axis that can be dropped without making a, b, c collinear; -1 if they are.
    [[nodiscard]] inline int projection_axis( const point3d& a, const point3d& b, const point3d& c )
    {
        for ( int axis = 2; axis >= 0; --axis )
        {
            if ( orient2d( drop_axis( a, axis ), drop_axis( b, axis ), drop_axis( c, axis ) ) != sign::zero )
            {
                return axis;
            }
        }
        return -1;
    }

    /// Also for coincident points.
    [[nodiscard]] inline bool collinear( const point3d& a, const point3d& b, const point3d& c )
    {
        return projection_axis( a, b, c ) < 0;
    }

    /// By x, then y, then z.
    [[nodiscard]] inline bool lex_less( const point3d& a, const point3d& b ) noexcept
    {
        if ( a[ 0 ] != b[ 0 ] ) return a[ 0 ] < b[ 0 ];
        if ( a[ 1 ] != b[ 1 ] ) return a[ 1 ] < b[ 1 ];
        return a[ 2 ] < b[ 2 ];
    }
    [[nodiscard]] inline bool lex_less( const point2d& a, const point2d& b ) noexcept
    {
        if ( a.x != b.x ) return a.x < b.x;
        return a.y < b.y;
    }
} // namespace tetramesh::geometry
