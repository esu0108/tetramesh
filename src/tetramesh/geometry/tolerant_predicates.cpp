#include "tetramesh/geometry/tolerant_predicates.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace tetramesh::geometry
{
    namespace
    {
        // Points on a segment or in a triangle lie in the planes of all its vertices.
        bool lies_in( const point_store& s, index_t v, index_t plane )
        {
            const affine_form f = s.form( v );
            const auto contains = [ & ]( index_t x )
            {
                return x < s.input_count() && s.planes().contains( plane, x );
            };
            if ( !contains( f.base ) ) return false;
            for ( std::size_t k = 0; k < f.terms; ++k )
                if ( !contains( f.to[ k ] ) ) return false;
            return true;
        }

        // A determinant, and the sum of the lengths of its gradients by the points.
        struct estimate
        {
            double value;
            double gradient;

            [[nodiscard]] bool within( double error ) const { return std::abs( value ) <= error * gradient; }
        };

        // The largest absolute coordinate.
        template <std::size_t N>
        double extent( const std::array<point3d, N>& x )
        {
            double largest = 0;
            for ( const point3d& p : x )
                for ( const double c : p ) largest = std::max( largest, std::abs( c ) );
            return largest;
        }

        // The upper bounds of the gradients are derived in docs/en/numerics.md, section 6.

        // det of the rows x, which are relative to a fourth point.
        double volume( const std::array<point3d, 3>& x )
        {
            return dot( x[ 0 ], cross( x[ 1 ], x[ 2 ] ) );
        }
        double volume_gradient( const std::array<point3d, 3>& x )
        {
            const point3d a = cross( x[ 1 ], x[ 2 ] ), b = cross( x[ 2 ], x[ 0 ] ), c = cross( x[ 0 ], x[ 1 ] );
            return length( a ) + length( b ) + length( c ) + length( add( add( a, b ), c ) );
        }
        double max_volume_gradient( const std::array<point3d, 3>& x )
        {
            const double m = extent( x );
            return 20 * m * m;
        }

        // det of the rows ( u, v, |x|^2 ).
        estimate circle( const std::array<point3d, 3>& x, std::size_t u, std::size_t v )
        {
            std::array<double, 3> lift{};
            for ( std::size_t i = 0; i < 3; ++i ) lift[ i ] = dot( x[ i ], x[ i ] );
            estimate e{ 0, 0 };
            point3d sum{};
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const std::size_t j = ( i + 1 ) % 3, k = ( i + 2 ) % 3;
                const double area = x[ j ][ u ] * x[ k ][ v ] - x[ j ][ v ] * x[ k ][ u ];
                point3d g = scale( x[ i ], 2 * area );
                g[ u ] += x[ j ][ v ] * lift[ k ] - lift[ j ] * x[ k ][ v ];
                g[ v ] += lift[ j ] * x[ k ][ u ] - x[ j ][ u ] * lift[ k ];
                e.value += lift[ i ] * area;
                e.gradient += length( g );
                sum = add( sum, g );
            }
            e.gradient += length( sum );
            return e;
        }

        // det of the rows ( x, |x|^2 ), up to the sign.
        double sphere( const std::array<point3d, 4>& x )
        {
            const point3d ab = cross( x[ 0 ], x[ 1 ] ), cd = cross( x[ 2 ], x[ 3 ] );
            return dot( x[ 0 ], x[ 0 ] ) * dot( x[ 1 ], cd ) - dot( x[ 1 ], x[ 1 ] ) * dot( x[ 0 ], cd ) +
                   dot( x[ 2 ], x[ 2 ] ) * dot( x[ 3 ], ab ) - dot( x[ 3 ], x[ 3 ] ) * dot( x[ 2 ], ab );
        }
        double sphere_gradient( const std::array<point3d, 4>& x )
        {
            double lengths = 0;
            point3d sum{};
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const point3d &p = x[ ( i + 1 ) % 4 ], &q = x[ ( i + 2 ) % 4 ], &r = x[ ( i + 3 ) % 4 ];
                const point3d pq = cross( p, q ), qr = cross( q, r ), rp = cross( r, p );
                const point3d by_lift =
                    add( add( scale( qr, dot( p, p ) ), scale( rp, dot( q, q ) ) ), scale( pq, dot( r, r ) ) );
                const point3d g = sub( scale( x[ i ], 2 * dot( p, qr ) ), by_lift );
                lengths += length( g );
                sum = add( sum, scale( g, i % 2 == 0 ? 1.0 : -1.0 ) );
            }
            return lengths + length( sum );
        }
        double max_sphere_gradient( const std::array<point3d, 4>& x )
        {
            const double m = extent( x );
            return 400 * m * m * m * m;
        }
    } // namespace

    bool share_plane( const point_store& s, index_t a, index_t b, index_t c, index_t d )
    {
        const index_t base = s.form( a ).base;
        if ( base >= s.input_count() ) return false;
        for ( const index_t plane : s.planes().at( base ) )
            if ( lies_in( s, a, plane ) && lies_in( s, b, plane ) && lies_in( s, c, plane ) && lies_in( s, d, plane ) )
                return true;
        return false;
    }

    namespace detail
    {
        bool nearly_coplanar( const point_store& s, index_t a, index_t b, index_t c, index_t d )
        {
            const point3d& origin = s.approx( d );
            const std::array<point3d, 3> x{ sub( s.approx( a ), origin ), sub( s.approx( b ), origin ),
                                            sub( s.approx( c ), origin ) };
            const double value = std::abs( volume( x ) );
            const double tolerance = s.planes().sign_tolerance();
            // Points of one plane are not farther than this from each other's.
            const double in_plane = 4 * tolerance;
            if ( value > in_plane * max_volume_gradient( x ) ) return false;
            const double gradient = volume_gradient( x );
            if ( value <= tolerance * gradient ) return true;
            if ( value > in_plane * gradient ) return false;
            return share_plane( s, a, b, c, d );
        }

        bool nearly_cocircular( const point_store& s, index_t a, index_t b, index_t c, index_t p, std::size_t u,
                                std::size_t v )
        {
            const point3d& origin = s.approx( p );
            return circle( { sub( s.approx( a ), origin ), sub( s.approx( b ), origin ), sub( s.approx( c ), origin ) },
                           u, v )
                .within( s.planes().sign_tolerance() );
        }

        int widest_projection( const point_store& s, index_t a, index_t b, index_t c )
        {
            const point3d& origin = s.approx( a );
            const point3d n = triangle_normal( origin, s.approx( b ), s.approx( c ) );
            int widest = 2;
            for ( const int axis : { 1, 0 } )
                if ( std::abs( n[ static_cast<std::size_t>( axis ) ] ) >
                     std::abs( n[ static_cast<std::size_t>( widest ) ] ) )
                    widest = axis;
            return widest;
        }

        std::optional<sign> insphere_by_planes( const point_store& s, index_t a, index_t b, index_t c, index_t d,
                                                index_t e )
        {
            const std::array<index_t, 4> t{ a, b, c, d };
            // A plane cuts the sphere in the circle of its three vertices.
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t x = t[ ( i + 1 ) % 4 ], y = t[ ( i + 2 ) % 4 ], z = t[ ( i + 3 ) % 4 ];
                if ( !share_plane( s, e, x, y, z ) ) continue;
                const int inside = to_int( incircle_coplanar( s, x, y, z, e ) );
                return static_cast<sign>( to_int( orient3d( s, a, b, c, d ) ) * inside );
            }
            const point3d& origin = s.approx( e );
            const std::array<point3d, 4> x{ sub( s.approx( a ), origin ), sub( s.approx( b ), origin ),
                                            sub( s.approx( c ), origin ), sub( s.approx( d ), origin ) };
            const double value = std::abs( sphere( x ) );
            const double tolerance = s.planes().sign_tolerance();
            if ( value > tolerance * max_sphere_gradient( x ) ) return std::nullopt;
            if ( value <= tolerance * sphere_gradient( x ) ) return sign::zero;
            return std::nullopt;
        }
    } // namespace detail
} // namespace tetramesh::geometry
