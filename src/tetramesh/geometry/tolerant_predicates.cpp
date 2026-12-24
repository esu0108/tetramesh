#include "tetramesh/geometry/tolerant_predicates.hpp"

#include "tetramesh/geometry/vec3.hpp"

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

        // det[ a, b, c ], where these are relative to a fourth point.
        estimate volume( const point3d& a, const point3d& b, const point3d& c )
        {
            const point3d ga = cross( b, c ), gb = cross( c, a ), gc = cross( a, b );
            return { dot( a, ga ), length( ga ) + length( gb ) + length( gc ) + length( add( add( ga, gb ), gc ) ) };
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
        estimate sphere( const std::array<point3d, 4>& x )
        {
            estimate e{ 0, 0 };
            point3d sum{};
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const point3d &p = x[ ( i + 1 ) % 4 ], &q = x[ ( i + 2 ) % 4 ], &r = x[ ( i + 3 ) % 4 ];
                const point3d pq = cross( p, q ), qr = cross( q, r ), rp = cross( r, p );
                const double part = dot( p, qr );
                const point3d by_lift =
                    add( add( scale( qr, dot( p, p ) ), scale( rp, dot( q, q ) ) ), scale( pq, dot( r, r ) ) );
                const point3d g = sub( scale( x[ i ], 2 * part ), by_lift );
                const double alternating = i % 2 == 0 ? 1.0 : -1.0;
                e.value += alternating * dot( x[ i ], x[ i ] ) * part;
                e.gradient += length( g );
                sum = add( sum, scale( g, alternating ) );
            }
            e.gradient += length( sum );
            return e;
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
            const estimate e =
                volume( sub( s.approx( a ), origin ), sub( s.approx( b ), origin ), sub( s.approx( c ), origin ) );
            const double tolerance = s.planes().tolerance();
            if ( e.within( tolerance ) ) return true;
            // Farther than points of one plane can be from each other's.
            if ( !e.within( 4 * tolerance ) ) return false;
            return share_plane( s, a, b, c, d );
        }

        bool nearly_cocircular( const point_store& s, index_t a, index_t b, index_t c, index_t p, std::size_t u,
                                std::size_t v )
        {
            const point3d& origin = s.approx( p );
            return circle( { sub( s.approx( a ), origin ), sub( s.approx( b ), origin ), sub( s.approx( c ), origin ) },
                           u, v )
                .within( s.planes().tolerance() );
        }

        int widest_projection( const point_store& s, index_t a, index_t b, index_t c )
        {
            const point3d& origin = s.approx( a );
            const point3d n = cross( sub( s.approx( b ), origin ), sub( s.approx( c ), origin ) );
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
            const estimate det = sphere( { sub( s.approx( a ), origin ), sub( s.approx( b ), origin ),
                                           sub( s.approx( c ), origin ), sub( s.approx( d ), origin ) } );
            if ( det.within( s.planes().tolerance() ) ) return sign::zero;
            return std::nullopt;
        }
    } // namespace detail
} // namespace tetramesh::geometry
