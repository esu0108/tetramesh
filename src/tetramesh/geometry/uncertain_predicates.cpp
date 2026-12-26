#include "tetramesh/geometry/uncertain_predicates.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace tetramesh::geometry
{
    namespace
    {
        // The input points that define v: itself, or the vertices of its segment or triangle. For a
        // point inside the volume it is v, which has no planes.
        class defining_points
        {
        public:
            defining_points( const point_store& s, index_t v )
            {
                const affine_form f = s.form( v );
                m_points[ 0 ] = f.base;
                for ( std::size_t k = 0; k < f.terms; ++k ) m_points[ k + 1 ] = f.to[ k ];
                m_count = f.terms + 1;
            }
            [[nodiscard]] const index_t* begin() const noexcept { return m_points.data(); }
            [[nodiscard]] const index_t* end() const noexcept { return m_points.data() + m_count; }

        private:
            std::array<index_t, 3> m_points{};
            std::size_t m_count;
        };

        // A point on a segment or in a triangle lies in the planes of all its vertices, and is as
        // uncertain as they are.
        bool lies_in( const point_store& s, index_t v, index_t plane )
        {
            const defining_points d( s, v );
            return std::all_of( d.begin(), d.end(),
                                [ & ]( index_t x )
                                {
                                    return s.planes().contains( plane, x );
                                } );
        }
        double error_of( const point_store& s, index_t v )
        {
            double largest = 0;
            for ( const index_t x : defining_points( s, v ) ) largest = std::max( largest, s.planes().error( x ) );
            return largest;
        }

        // Whether moving each point by its error can change the sign of a determinant.
        // gradients(): those with respect to the points. gradient_bound: not below the sum of their
        // lengths, and faster to compute; docs/en/numerics.md, section 6, derives the bounds.
        template <std::size_t N, typename Gradients>
        bool is_uncertain( const point_store& s, const std::array<index_t, N>& points, double determinant,
                           double gradient_bound, Gradients&& gradients )
        {
            const double value = std::abs( determinant );
            if ( value > s.planes().largest_error() * gradient_bound ) return false;
            const std::array<point3d, N> g = gradients();
            double change = 0;
            for ( std::size_t i = 0; i < N; ++i ) change += error_of( s, points[ i ] ) * length( g[ i ] );
            return value <= change;
        }

        // The points relative to the last one.
        template <std::size_t N>
        std::array<point3d, N - 1> relative_to_last( const point_store& s, const std::array<index_t, N>& points )
        {
            std::array<point3d, N - 1> x;
            const point3d& origin = s.approx( points[ N - 1 ] );
            for ( std::size_t i = 0; i + 1 < N; ++i ) x[ i ] = sub( s.approx( points[ i ] ), origin );
            return x;
        }

        // The largest absolute coordinate.
        template <std::size_t N>
        double extent( const std::array<point3d, N>& x )
        {
            double largest = 0;
            for ( const point3d& p : x )
                for ( const double c : p ) largest = std::max( largest, std::abs( c ) );
            return largest;
        }

        // In the gradients below, the last one is that of the origin.

        // det of the rows x.
        double volume( const std::array<point3d, 3>& x )
        {
            return dot( x[ 0 ], cross( x[ 1 ], x[ 2 ] ) );
        }
        std::array<point3d, 4> volume_gradients( const std::array<point3d, 3>& x )
        {
            const point3d a = cross( x[ 1 ], x[ 2 ] ), b = cross( x[ 2 ], x[ 0 ] ), c = cross( x[ 0 ], x[ 1 ] );
            return { a, b, c, add( add( a, b ), c ) };
        }

        // det of the rows ( u, v, |x|^2 ).
        double circle( const std::array<point3d, 3>& x, std::size_t u, std::size_t v )
        {
            double det = 0;
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const point3d &p = x[ ( i + 1 ) % 3 ], &q = x[ ( i + 2 ) % 3 ];
                det += dot( x[ i ], x[ i ] ) * ( p[ u ] * q[ v ] - p[ v ] * q[ u ] );
            }
            return det;
        }
        std::array<point3d, 4> circle_gradients( const std::array<point3d, 3>& x, std::size_t u, std::size_t v )
        {
            std::array<point3d, 4> g{};
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const point3d &p = x[ ( i + 1 ) % 3 ], &q = x[ ( i + 2 ) % 3 ];
                const double pp = dot( p, p ), qq = dot( q, q );
                g[ i ] = scale( x[ i ], 2 * ( p[ u ] * q[ v ] - p[ v ] * q[ u ] ) );
                g[ i ][ u ] += p[ v ] * qq - pp * q[ v ];
                g[ i ][ v ] += pp * q[ u ] - p[ u ] * qq;
                g[ 3 ] = add( g[ 3 ], g[ i ] );
            }
            return g;
        }

        // det of the rows ( x, |x|^2 ), up to the sign.
        double sphere( const std::array<point3d, 4>& x )
        {
            const point3d ab = cross( x[ 0 ], x[ 1 ] ), cd = cross( x[ 2 ], x[ 3 ] );
            return dot( x[ 0 ], x[ 0 ] ) * dot( x[ 1 ], cd ) - dot( x[ 1 ], x[ 1 ] ) * dot( x[ 0 ], cd ) +
                   dot( x[ 2 ], x[ 2 ] ) * dot( x[ 3 ], ab ) - dot( x[ 3 ], x[ 3 ] ) * dot( x[ 2 ], ab );
        }
        std::array<point3d, 5> sphere_gradients( const std::array<point3d, 4>& x )
        {
            std::array<point3d, 5> g{};
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const point3d &p = x[ ( i + 1 ) % 4 ], &q = x[ ( i + 2 ) % 4 ], &r = x[ ( i + 3 ) % 4 ];
                const point3d pq = cross( p, q ), qr = cross( q, r ), rp = cross( r, p );
                const point3d by_lift =
                    add( add( scale( qr, dot( p, p ) ), scale( rp, dot( q, q ) ) ), scale( pq, dot( r, r ) ) );
                g[ i ] = sub( scale( x[ i ], 2 * dot( p, qr ) ), by_lift );
                g[ 4 ] = add( g[ 4 ], scale( g[ i ], i % 2 == 0 ? 1.0 : -1.0 ) );
            }
            return g;
        }
    } // namespace

    bool share_plane( const point_store& s, index_t a, index_t b, index_t c, index_t d )
    {
        for ( const index_t plane : s.planes().at( s.form( a ).base ) )
            if ( lies_in( s, a, plane ) && lies_in( s, b, plane ) && lies_in( s, c, plane ) && lies_in( s, d, plane ) )
                return true;
        return false;
    }

    namespace detail
    {
        bool may_be_coplanar( const point_store& s, index_t a, index_t b, index_t c, index_t d )
        {
            if ( share_plane( s, a, b, c, d ) ) return true;
            const std::array points{ a, b, c, d };
            const auto x = relative_to_last( s, points );
            const double m = extent( x );
            return is_uncertain( s, points, volume( x ), 20 * m * m,
                                 [ & ]
                                 {
                                     return volume_gradients( x );
                                 } );
        }

        bool may_be_cocircular( const point_store& s, index_t a, index_t b, index_t c, index_t p, std::size_t u,
                                std::size_t v )
        {
            const std::array points{ a, b, c, p };
            const auto x = relative_to_last( s, points );
            const double m = extent( x );
            return is_uncertain( s, points, circle( x, u, v ), 100 * m * m * m,
                                 [ & ]
                                 {
                                     return circle_gradients( x, u, v );
                                 } );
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
            const std::array points{ a, b, c, d, e };
            const auto x = relative_to_last( s, points );
            const double m = extent( x );
            const bool uncertain = is_uncertain( s, points, sphere( x ), 400 * m * m * m * m,
                                                 [ & ]
                                                 {
                                                     return sphere_gradients( x );
                                                 } );
            return uncertain ? std::optional( sign::zero ) : std::nullopt;
        }
    } // namespace detail
} // namespace tetramesh::geometry
