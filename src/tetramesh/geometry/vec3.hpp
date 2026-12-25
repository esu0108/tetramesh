#pragma once
// Rounded arithmetic: never for decisions that must be exact.

#include "tetramesh/geometry/point.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace tetramesh::geometry
{
    [[nodiscard]] inline point3d sub( const point3d& a, const point3d& b )
    {
        return { a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ], a[ 2 ] - b[ 2 ] };
    }
    [[nodiscard]] inline point3d add( const point3d& a, const point3d& b )
    {
        return { a[ 0 ] + b[ 0 ], a[ 1 ] + b[ 1 ], a[ 2 ] + b[ 2 ] };
    }
    [[nodiscard]] inline point3d scale( const point3d& a, double s )
    {
        return { a[ 0 ] * s, a[ 1 ] * s, a[ 2 ] * s };
    }
    [[nodiscard]] inline double dot( const point3d& a, const point3d& b )
    {
        return a[ 0 ] * b[ 0 ] + a[ 1 ] * b[ 1 ] + a[ 2 ] * b[ 2 ];
    }
    [[nodiscard]] inline double length( const point3d& a )
    {
        return std::sqrt( dot( a, a ) );
    }
    [[nodiscard]] inline point3d cross( const point3d& a, const point3d& b )
    {
        return { a[ 1 ] * b[ 2 ] - a[ 2 ] * b[ 1 ], a[ 2 ] * b[ 0 ] - a[ 0 ] * b[ 2 ],
                 a[ 0 ] * b[ 1 ] - a[ 1 ] * b[ 0 ] };
    }

    /// Its length is twice the area.
    [[nodiscard]] inline point3d triangle_normal( const point3d& a, const point3d& b, const point3d& c )
    {
        return cross( sub( b, a ), sub( c, a ) );
    }

    [[nodiscard]] inline point3d triangle_center( const point3d& a, const point3d& b, const point3d& c )
    {
        return scale( add( a, add( b, c ) ), 1.0 / 3 );
    }

    /// Of the angle at v in the triangle v p q.
    [[nodiscard]] inline double cotangent( const point3d& v, const point3d& p, const point3d& q )
    {
        const point3d x = sub( p, v ), y = sub( q, v );
        return dot( x, y ) / length( cross( x, y ) );
    }

    /// That of the smallest angle of the triangle: smaller is better.
    [[nodiscard]] inline double largest_cotangent( const point3d& a, const point3d& b, const point3d& c )
    {
        return std::max( { cotangent( a, b, c ), cotangent( b, c, a ), cotangent( c, a, b ) } );
    }

    /// Nothing for the zero vector or values that are not finite.
    [[nodiscard]] inline std::optional<point3d> unit_vector( const point3d& v )
    {
        // First by the largest value, which cannot overflow.
        const double largest = std::max( { std::fabs( v[ 0 ] ), std::fabs( v[ 1 ] ), std::fabs( v[ 2 ] ) } );
        if ( !is_finite( v ) || !( largest > 0 ) ) return std::nullopt;
        const point3d scaled{ v[ 0 ] / largest, v[ 1 ] / largest, v[ 2 ] / largest };
        return scale( scaled, 1.0 / length( scaled ) );
    }

    [[nodiscard]] inline point3d triangle_circumcenter( const point3d& a, const point3d& b, const point3d& c )
    {
        const point3d ab = sub( b, a ), ac = sub( c, a );
        const point3d n = cross( ab, ac );
        const double den = 2.0 * dot( n, n );
        const point3d num = add( scale( cross( n, ab ), dot( ac, ac ) ), scale( cross( ac, n ), dot( ab, ab ) ) );
        return add( a, scale( num, 1.0 / den ) );
    }

    /// Not finite if the points are coplanar.
    [[nodiscard]] inline point3d tetrahedron_circumcenter( const point3d& a, const point3d& b, const point3d& c,
                                                           const point3d& d )
    {
        const point3d ab = sub( b, a ), ac = sub( c, a ), ad = sub( d, a );
        const double den = 2.0 * dot( ab, cross( ac, ad ) );
        const point3d num =
            add( add( scale( cross( ac, ad ), dot( ab, ab ) ), scale( cross( ad, ab ), dot( ac, ac ) ) ),
                 scale( cross( ab, ac ), dot( ad, ad ) ) );
        return add( a, scale( num, 1.0 / den ) );
    }

    [[nodiscard]] inline double point_distance2( const point3d& p, const point3d& q )
    {
        const point3d d = sub( p, q );
        return dot( d, d );
    }

    /// Of the point a + t * ab of a segment, 0 <= t <= 1, that is nearest to a + ap: its t.
    [[nodiscard]] inline double nearest_parameter( const point3d& ap, const point3d& ab )
    {
        const double length2 = dot( ab, ab );
        return length2 > 0 ? std::clamp( dot( ap, ab ) / length2, 0.0, 1.0 ) : 0.0;
    }

    /// From p to segment ab.
    [[nodiscard]] inline double segment_distance2( const point3d& p, const point3d& a, const point3d& b )
    {
        const point3d ab = sub( b, a ), ap = sub( p, a );
        const point3d d = sub( ap, scale( ab, nearest_parameter( ap, ab ) ) );
        return dot( d, d );
    }

    /// The point of the segment nearest to p.
    [[nodiscard]] inline point3d nearest_in_segment( const point3d& p, const point3d& a, const point3d& b )
    {
        const point3d ab = sub( b, a );
        return add( a, scale( ab, nearest_parameter( sub( p, a ), ab ) ) );
    }
} // namespace tetramesh::geometry
