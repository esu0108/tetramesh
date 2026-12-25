#include "tetramesh/geometry/distance.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>

namespace tetramesh::geometry
{
    namespace
    {
        // The triangle opposite corner i, and corner i.
        std::array<point3d, 4> face_and_apex( const tetrahedron_corners& t, std::size_t i )
        {
            return { t[ ( i + 1 ) % 4 ], t[ ( i + 2 ) % 4 ], t[ ( i + 3 ) % 4 ], t[ i ] };
        }

        // Whether a sine is taken for 0, given its square as a fraction.
        bool almost_zero( double numerator, double denominator )
        {
            constexpr double least_sine = 1e-8;
            return !( numerator > least_sine * least_sine * denominator );
        }

        // Of the triangle a b c. Nothing if the angle at a is almost 0 or 180 degrees, as rounding
        // could decide the direction. The triangle is then as good as its sides.
        std::optional<point3d> reliable_normal( const point3d& ab, const point3d& ac )
        {
            const point3d n = cross( ab, ac );
            if ( almost_zero( dot( n, n ), dot( ab, ab ) * dot( ac, ac ) ) ) return std::nullopt;
            return n;
        }

        struct scaled_height
        {
            point3d normal; // not of unit length
            double height;  // times the length of the normal
        };

        // Nothing if p does not project into the triangle.
        std::optional<scaled_height> height_above( const point3d& p, const point3d& a, const point3d& b,
                                                   const point3d& c )
        {
            const point3d ab = sub( b, a ), ac = sub( c, a ), ap = sub( p, a );
            const std::optional<point3d> n = reliable_normal( ab, ac );
            if ( !n ) return std::nullopt;
            const double nn = dot( *n, *n );
            // Barycentric coordinates of the projection.
            const double u = dot( cross( ab, ap ), *n ) / nn; // of c
            const double w = dot( cross( ap, ac ), *n ) / nn; // of b
            if ( !( u >= 0 && w >= 0 && u + w <= 1 ) ) return std::nullopt;
            return scaled_height{ *n, dot( ap, *n ) };
        }

        // Whether a plane with this normal separates them. Any vector will do.
        bool separated_along( const point3d& normal, const tetrahedron_corners& t, const bounding_box& box )
        {
            double box_low = 0, box_high = 0;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const double x = normal[ k ] * box.lo[ k ], y = normal[ k ] * box.hi[ k ];
                box_low += std::min( x, y );
                box_high += std::max( x, y );
            }
            const auto [ low, high ] = std::minmax(
                { dot( normal, t[ 0 ] ), dot( normal, t[ 1 ] ), dot( normal, t[ 2 ] ), dot( normal, t[ 3 ] ) } );
            return high < box_low || low > box_high;
        }

        // An upper bound of the squared distance of the segments pq and rs: exact unless an end is
        // nearest.
        double sides_distance2( const point3d& p, const point3d& q, const point3d& r, const point3d& s )
        {
            const point3d u = sub( q, p ), v = sub( s, r ), w = sub( p, r );
            const double uu = dot( u, u ), vv = dot( v, v ), uv = dot( u, v );
            const double det = uu * vv - uv * uv;
            if ( !( det > 0 ) ) return bounding_box::inf;
            const double at = ( uv * dot( v, w ) - vv * dot( u, w ) ) / det;
            if ( !( at > 0 && at < 1 ) ) return bounding_box::inf;
            return segment_distance2( add( p, scale( u, at ) ), r, s );
        }

        // An upper bound of the squared distance of pq and the triangle: that of the point where pq
        // crosses its plane. The normal need not be reliable, as any point of pq gives a bound.
        double crossing_distance2( const point3d& p, const point3d& q, const triangle_corners& t )
        {
            const point3d n = triangle_normal( t[ 0 ], t[ 1 ], t[ 2 ] );
            const double at_p = dot( n, sub( p, t[ 0 ] ) ), at_q = dot( n, sub( q, t[ 0 ] ) );
            if ( !( at_p * at_q < 0 ) ) return bounding_box::inf;
            const point3d x = add( p, scale( sub( q, p ), at_p / ( at_p - at_q ) ) );
            return triangle_distance2( x, t[ 0 ], t[ 1 ], t[ 2 ] );
        }

        // Whether p is on the inner side of the face of a tetrahedron. False if the tetrahedron is
        // too flat to tell.
        bool on_inner_side( const point3d& p, const std::array<point3d, 4>& face_and_apex )
        {
            const auto& [ a, b, c, apex ] = face_and_apex;
            const std::optional<point3d> n = reliable_normal( sub( b, a ), sub( c, a ) );
            if ( !n ) return false;
            const point3d to_apex = sub( apex, a );
            const double height = dot( *n, to_apex );
            if ( almost_zero( height * height, dot( *n, *n ) * dot( to_apex, to_apex ) ) ) return false;
            return dot( *n, sub( p, a ) ) * height > 0;
        }

        // Whether t is on one side of the plane of the triangle, farther away than the limit
        // (squared).
        bool beyond_plane( const tetrahedron_corners& t, const triangle_corners& triangle, double limit )
        {
            const auto& [ a, b, c ] = triangle;
            const std::optional<point3d> n = reliable_normal( sub( b, a ), sub( c, a ) );
            if ( !n ) return false;
            const auto above = [ & ]( const point3d& p )
            {
                return dot( *n, sub( p, a ) );
            };
            const auto [ low, high ] =
                std::minmax( { above( t[ 0 ] ), above( t[ 1 ] ), above( t[ 2 ] ), above( t[ 3 ] ) } );
            const double d = std::max( low, -high );
            return d > 0 && d * d > limit * dot( *n, *n );
        }
    } // namespace

    double triangle_distance2( const point3d& p, const point3d& a, const point3d& b, const point3d& c )
    {
        if ( const auto above = height_above( p, a, b, c ) )
            return above->height * above->height / dot( above->normal, above->normal );
        return std::min( { segment_distance2( p, a, b ), segment_distance2( p, b, c ), segment_distance2( p, c, a ) } );
    }

    point3d nearest_in_triangle( const point3d& p, const point3d& a, const point3d& b, const point3d& c )
    {
        if ( const auto above = height_above( p, a, b, c ) )
            return sub( p, scale( above->normal, above->height / dot( above->normal, above->normal ) ) );
        const double ab = segment_distance2( p, a, b ), bc = segment_distance2( p, b, c ),
                     ca = segment_distance2( p, c, a );
        if ( ab <= bc && ab <= ca ) return nearest_in_segment( p, a, b );
        return bc <= ca ? nearest_in_segment( p, b, c ) : nearest_in_segment( p, c, a );
    }

    double tetrahedron_distance2( const point3d& p, const tetrahedron_corners& t )
    {
        bool inside = true;
        double nearest = bounding_box::inf;
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const auto face = face_and_apex( t, i );
            // Only a face with p beyond it can be the nearest.
            if ( on_inner_side( p, face ) ) continue;
            inside = false;
            nearest = std::min( nearest, triangle_distance2( p, face[ 0 ], face[ 1 ], face[ 2 ] ) );
        }
        return inside ? 0.0 : nearest;
    }

    double box_distance2( const point3d& p, const bounding_box& box )
    {
        double sum = 0;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const double d = std::max( { box.lo[ k ] - p[ k ], p[ k ] - box.hi[ k ], 0.0 } );
            sum += d * d;
        }
        return sum;
    }

    bool tetrahedron_overlaps( const tetrahedron_corners& t, const bounding_box& box )
    {
        bounding_box around;
        for ( const point3d& p : t ) around.include( p );
        if ( !around.overlaps( box ) ) return false;
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const auto [ a, b, c, apex ] = face_and_apex( t, i );
            if ( separated_along( triangle_normal( a, b, c ), t, box ) ) return false;
        }
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                const point3d e = sub( t[ j ], t[ i ] );
                // The products with the axes.
                for ( const point3d& normal :
                      { point3d{ 0, e[ 2 ], -e[ 1 ] }, point3d{ -e[ 2 ], 0, e[ 0 ] }, point3d{ e[ 1 ], -e[ 0 ], 0 } } )
                    if ( separated_along( normal, t, box ) ) return false;
            }
        return true;
    }

    bool within_distance( const tetrahedron_corners& t, const triangle_corners& triangle, double distance )
    {
        const double limit = distance * distance;
        if ( beyond_plane( t, triangle, limit ) ) return false;
        for ( const point3d& p : t )
            if ( triangle_distance2( p, triangle[ 0 ], triangle[ 1 ], triangle[ 2 ] ) <= limit ) return true;
        for ( const point3d& p : triangle )
            if ( tetrahedron_distance2( p, t ) <= limit ) return true;
        // No corner is near enough. The nearest points can still be on two sides, or on a side
        // and inside a face.
        for ( std::size_t e = 0; e < 3; ++e )
        {
            const point3d &a = triangle[ e ], &b = triangle[ ( e + 1 ) % 3 ];
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const auto [ x, y, z, apex ] = face_and_apex( t, i );
                if ( crossing_distance2( a, b, { x, y, z } ) <= limit ) return true;
                for ( std::size_t j = i + 1; j < 4; ++j )
                    if ( sides_distance2( a, b, t[ i ], t[ j ] ) <= limit ) return true;
            }
        }
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
                if ( crossing_distance2( t[ i ], t[ j ], triangle ) <= limit ) return true;
        return false;
    }
} // namespace tetramesh::geometry
