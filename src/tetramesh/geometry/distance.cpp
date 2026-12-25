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
            const point3d n = cross( ab, ac );
            const double nn = dot( n, n );
            if ( !( nn > 0 ) ) return std::nullopt;
            // Barycentric coordinates of the projection.
            const double u = dot( cross( ab, ap ), n ) / nn; // of c
            const double w = dot( cross( ap, ac ), n ) / nn; // of b
            if ( !( u >= 0 && w >= 0 && u + w <= 1 ) ) return std::nullopt;
            return scaled_height{ n, dot( ap, n ) };
        }

        // Whether a plane with this normal separates them.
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

        // Squared, of the segments pq and rs.
        double segments_distance2( const point3d& p, const point3d& q, const point3d& r, const point3d& s )
        {
            const point3d u = sub( q, p ), v = sub( s, r ), w = sub( p, r );
            const double uu = dot( u, u ), vv = dot( v, v ), uv = dot( u, v ), uw = dot( u, w ), vw = dot( v, w );
            const double det = uu * vv - uv * uv;
            // An inner point of both is nearest, or else an end of one of them.
            if ( det > 0 )
            {
                const double a = ( uv * vw - vv * uw ) / det, b = ( uu * vw - uv * uw ) / det;
                if ( a > 0 && a < 1 && b > 0 && b < 1 )
                {
                    const point3d d = sub( add( w, scale( u, a ) ), scale( v, b ) );
                    return dot( d, d );
                }
            }
            return std::min( { segment_distance2( p, r, s ), segment_distance2( q, r, s ), segment_distance2( r, p, q ),
                               segment_distance2( s, p, q ) } );
        }

        // Squared, from the triangle to where pq crosses its plane; infinity if it does not.
        double crossing_distance2( const point3d& p, const point3d& q, const triangle_corners& t )
        {
            const point3d n = triangle_normal( t[ 0 ], t[ 1 ], t[ 2 ] );
            const double at_p = dot( n, sub( p, t[ 0 ] ) ), at_q = dot( n, sub( q, t[ 0 ] ) );
            if ( !( at_p * at_q < 0 ) ) return bounding_box::inf;
            const point3d x = add( p, scale( sub( q, p ), at_p / ( at_p - at_q ) ) );
            return triangle_distance2( x, t[ 0 ], t[ 1 ], t[ 2 ] );
        }

        // Whether t is on one side of the plane of the triangle, farther away than the limit
        // (squared).
        bool beyond_plane( const tetrahedron_corners& t, const triangle_corners& triangle, double limit )
        {
            const point3d n = triangle_normal( triangle[ 0 ], triangle[ 1 ], triangle[ 2 ] );
            const double nn = dot( n, n );
            if ( !( nn > 0 ) ) return false;
            const auto above = [ & ]( const point3d& p )
            {
                return dot( n, sub( p, triangle[ 0 ] ) );
            };
            const auto [ low, high ] =
                std::minmax( { above( t[ 0 ] ), above( t[ 1 ] ), above( t[ 2 ] ), above( t[ 3 ] ) } );
            const double d = std::max( low, -high );
            return d > 0 && d * d > limit * nn;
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
            const auto [ a, b, c, apex ] = face_and_apex( t, i );
            const point3d n = triangle_normal( a, b, c );
            // Only a face with p beyond it can be the nearest.
            if ( dot( n, sub( p, a ) ) * dot( n, sub( apex, a ) ) > 0 ) continue;
            inside = false;
            nearest = std::min( nearest, triangle_distance2( p, a, b, c ) );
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
        for ( std::size_t e = 0; e < 3; ++e )
        {
            const point3d &a = triangle[ e ], &b = triangle[ ( e + 1 ) % 3 ];
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const auto [ x, y, z, apex ] = face_and_apex( t, i );
                if ( crossing_distance2( a, b, { x, y, z } ) <= limit ) return true;
                for ( std::size_t j = i + 1; j < 4; ++j )
                    if ( segments_distance2( a, b, t[ i ], t[ j ] ) <= limit ) return true;
            }
        }
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
                if ( crossing_distance2( t[ i ], t[ j ], triangle ) <= limit ) return true;
        return false;
    }
} // namespace tetramesh::geometry
