#include "tetramesh/geometry/point_store.hpp"

#include "tetramesh/geometry/determinants.hpp"
#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/uncertain_predicates.hpp"
#include "tetramesh/numeric/interval.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <initializer_list>

namespace tetramesh::geometry
{
    using detail::insphere_determinant;
    using detail::orient3d_determinant;
    using numeric::expansion;
    using numeric::interval;

    namespace
    {
        exact_coordinates exact_difference_coordinates( const point_store& s, index_t u, index_t v )
        {
            return detail::precise_difference<expansion>( s, u, v );
        }

        sign sign_of( const expansion& e ) noexcept
        {
            return static_cast<sign>( e.sign() );
        }

        // The axes that drop_axis() keeps, in its order.
        std::array<std::size_t, 2> kept_axes( int axis ) noexcept
        {
            switch ( axis )
            {
            case 0:
                return { 1, 2 };
            case 1:
                return { 2, 0 };
            default:
                return { 0, 1 };
            }
        }

        // Whether the explicit points that define the given points all lie in one plane;
        // then so do the points. Decides points on a common input facet without exact
        // arithmetic. False: not decided.
        bool coplanar_generators( const point_store& s, std::initializer_list<index_t> points )
        {
            std::array<index_t, 12> g{};
            std::size_t n = 0;
            for ( index_t v : points )
            {
                const affine_form f = s.form( v );
                g[ n++ ] = f.base;
                for ( std::size_t k = 0; k < f.terms; ++k ) g[ n++ ] = f.to[ k ];
            }
            const point3d& p0 = s.approx( g[ 0 ] );
            std::size_t i = 1;
            while ( i < n && s.approx( g[ i ] ) == p0 ) ++i;
            if ( i == n ) return true; // all equal
            const point3d& p1 = s.approx( g[ i ] );
            std::size_t j = i + 1;
            while ( j < n && collinear( p0, p1, s.approx( g[ j ] ) ) ) ++j;
            if ( j == n ) return true; // all collinear
            const point3d& p2 = s.approx( g[ j ] );
            for ( std::size_t k = 1; k < n; ++k )
            {
                if ( k == i || k == j ) continue;
                if ( orient3d( p0, p1, p2, s.approx( g[ k ] ) ) != sign::zero ) return false;
            }
            return true;
        }
    } // namespace

    namespace detail
    {
        coordinate_box difference_box( const point_store& s, index_t u, index_t v ) noexcept
        {
            // u - v as a sum of differences of explicit points, each rounded once: tight
            // for points close together.
            const affine_form fu = s.form( u ), fv = s.form( v );
            coordinate_box r{};
            const point3d& pu = s.approx( fu.base );
            const point3d& pv = s.approx( fv.base );
            for ( std::size_t k = 0; k < 3; ++k ) r[ k ] = numeric::difference( pu[ k ], pv[ k ] );
            const auto add_terms = [ &s, &r ]( const affine_form& f, bool negate )
            {
                const point3d& base = s.approx( f.base );
                for ( std::size_t t = 0; t < f.terms; ++t )
                {
                    const point3d& to = s.approx( f.to[ t ] );
                    const interval w = interval::point( f.coef[ t ] );
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        const interval term = w * numeric::difference( to[ k ], base[ k ] );
                        r[ k ] = negate ? r[ k ] - term : r[ k ] + term;
                    }
                }
            };
            add_terms( fu, false );
            add_terms( fv, true );
            return r;
        }

        // Filters on the rounded coordinates. With xt the rounded differences, e the
        // bound of their error, D the determinant and P the same expression with absolute
        // values and only +:
        // |D(x) - D(xt)| <= P(|xt| + e) - P(|xt|), and |fl(D(xt)) - D(xt)| <= theta
        // P(|xt|).
        // The sign is certain if |fl(D)| exceeds the sum. Proof: docs/en/numerics.md.
        namespace
        {
            int certify_rounded( double det, double p_hi, double p_lo, double theta ) noexcept
            {
                constexpr double margin = 16.0 * unit_roundoff;
                const double upper = p_hi * ( 1.0 + margin );
                const double lower = p_lo * ( 1.0 - margin );
                // Relative bounds need normal numbers.
                if ( !std::isfinite( det ) || !std::isfinite( upper ) || upper < 0x1p-900 ) return 0;
                const double bound = ( ( upper - lower ) + theta * upper ) * ( 1.0 + 8.0 * unit_roundoff );
                if ( det > bound ) return 1;
                if ( -det > bound ) return -1;
                return 0;
            }

            int certify_quickly( double det, double bound ) noexcept
            {
                if ( !std::isfinite( det ) || !std::isfinite( bound ) ) return 0;
                if ( det > bound ) return 1;
                if ( -det > bound ) return -1;
                return 0;
            }
        } // namespace

        int orient3d_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d ) noexcept
        {
            const rounded_differences<3> x( s, { a, b, c }, d );
            const double det = orient3d_determinant( x.v[ 0 ], x.v[ 1 ], x.v[ 2 ] );
            if ( const int quick = certify_quickly( det, x.determinant_error( orient3d_shape ) ); quick != 0 )
                return -quick;
            const auto p = [ & ]( double grow )
            {
                const auto m = x.magnitudes( grow );
                return orient3d_determinant( m[ 0 ], m[ 1 ], m[ 2 ] ).value;
            };
            return -certify_rounded( det, p( 1.0 ), p( 0.0 ), orient3d_shape.theta );
        }

        int insphere_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e ) noexcept
        {
            const rounded_differences<4> x( s, { a, b, c, d }, e );
            const double det = insphere_determinant( x.v[ 0 ], x.v[ 1 ], x.v[ 2 ], x.v[ 3 ] );
            if ( const int quick = certify_quickly( det, x.determinant_error( insphere_shape ) ); quick != 0 )
                return -quick;
            const auto p = [ & ]( double grow )
            {
                const auto m = x.magnitudes( grow );
                return insphere_determinant( m[ 0 ], m[ 1 ], m[ 2 ], m[ 3 ] ).value;
            };
            return -certify_rounded( det, p( 1.0 ), p( 0.0 ), insphere_shape.theta );
        }

        int orient3d_interval( const point_store& s, index_t a, index_t b, index_t c, index_t d ) noexcept
        {
            return -orient3d_determinant( difference_box( s, a, d ), difference_box( s, b, d ),
                                          difference_box( s, c, d ) )
                        .certain_sign();
        }

        int insphere_interval( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e ) noexcept
        {
            return -insphere_determinant( difference_box( s, a, e ), difference_box( s, b, e ),
                                          difference_box( s, c, e ), difference_box( s, d, e ) )
                        .certain_sign();
        }
    } // namespace detail

    sign orient3d( const point_store& s, index_t a, index_t b, index_t c, index_t d )
    {
        if ( s.any_uncertain( std::array{ a, b, c, d } ) && detail::may_be_coplanar( s, a, b, c, d ) )
            return sign::zero;
        if ( s.is_explicit( a ) && s.is_explicit( b ) && s.is_explicit( c ) && s.is_explicit( d ) )
        {
            return orient3d( s.approx( a ), s.approx( b ), s.approx( c ), s.approx( d ) );
        }
        if ( const int f = detail::orient3d_rounded( s, a, b, c, d ); f != 0 ) return static_cast<sign>( f );
        // No filter can decide points on a common facet.
        if ( coplanar_generators( s, { a, b, c, d } ) ) return sign::zero;
        return -sign_of( orient3d_determinant( exact_difference_coordinates( s, a, d ),
                                               exact_difference_coordinates( s, b, d ),
                                               exact_difference_coordinates( s, c, d ) ) );
    }

    sign orient3d( const point_store& s, index_t a, index_t b, index_t c, const point3d& d )
    {
        if ( s.is_explicit( a ) && s.is_explicit( b ) && s.is_explicit( c ) )
        {
            return orient3d( s.approx( a ), s.approx( b ), s.approx( c ), d );
        }
        const exact_coordinates pd{ expansion( d[ 0 ] ), expansion( d[ 1 ] ), expansion( d[ 2 ] ) };
        const auto minus_d = [ &s, &pd ]( index_t v )
        {
            const exact_coordinates p = s.exact( v );
            return exact_coordinates{ p[ 0 ] - pd[ 0 ], p[ 1 ] - pd[ 1 ], p[ 2 ] - pd[ 2 ] };
        };
        return -sign_of( orient3d_determinant( minus_d( a ), minus_d( b ), minus_d( c ) ) );
    }

    sign insphere( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e )
    {
        if ( s.any_uncertain( std::array{ a, b, c, d, e } ) )
            if ( const auto decided = detail::insphere_by_planes( s, a, b, c, d, e ) ) return *decided;
        if ( s.is_explicit( a ) && s.is_explicit( b ) && s.is_explicit( c ) && s.is_explicit( d ) &&
             s.is_explicit( e ) )
        {
            return insphere( s.approx( a ), s.approx( b ), s.approx( c ), s.approx( d ), s.approx( e ) );
        }
        if ( const int f = detail::insphere_rounded( s, a, b, c, d, e ); f != 0 ) return static_cast<sign>( f );
        return -sign_of(
            insphere_determinant( exact_difference_coordinates( s, a, e ), exact_difference_coordinates( s, b, e ),
                                  exact_difference_coordinates( s, c, e ), exact_difference_coordinates( s, d, e ) ) );
    }

    sign orient2d_dropped( const point_store& s, index_t a, index_t b, index_t c, int axis )
    {
        if ( s.is_explicit( a ) && s.is_explicit( b ) && s.is_explicit( c ) )
        {
            return orient2d( drop_axis( s.approx( a ), axis ), drop_axis( s.approx( b ), axis ),
                             drop_axis( s.approx( c ), axis ) );
        }
        const auto [ u, v ] = kept_axes( axis );
        {
            const coordinate_box ac = detail::difference_box( s, a, c ), bc = detail::difference_box( s, b, c );
            const interval det = ac[ u ] * bc[ v ] - ac[ v ] * bc[ u ];
            if ( const int f = det.certain_sign(); f != 0 ) return static_cast<sign>( f );
        }
        const exact_coordinates ac = exact_difference_coordinates( s, a, c );
        const exact_coordinates bc = exact_difference_coordinates( s, b, c );
        return sign_of( ac[ u ] * bc[ v ] - ac[ v ] * bc[ u ] );
    }

    int projection_axis( const point_store& s, index_t a, index_t b, index_t c )
    {
        // The projection along a plane is only rounding.
        if ( s.has_planes() )
            if ( const int axis = detail::widest_projection( s, a, b, c );
                 orient2d_dropped( s, a, b, c, axis ) != sign::zero )
                return axis;
        for ( int axis = 2; axis >= 0; --axis )
        {
            if ( orient2d_dropped( s, a, b, c, axis ) != sign::zero ) return axis;
        }
        return -1;
    }

    sign incircle_coplanar( const point_store& s, index_t a, index_t b, index_t c, index_t p )
    {
        const int axis = projection_axis( s, a, b, c );
        assert( axis >= 0 );
        const auto [ u, v ] = kept_axes( axis );
        if ( s.any_uncertain( std::array{ a, b, c, p } ) && detail::may_be_cocircular( s, a, b, c, p, u, v ) )
            return sign::zero;
        const int o2 = static_cast<int>( orient2d_dropped( s, a, b, c, axis ) );
        const auto combine = [ o2 ]( int det_sign )
        {
            const int r = det_sign * o2;
            return r > 0 ? sign::positive : ( r < 0 ? sign::negative : sign::zero );
        };
        const interval det =
            detail::circle_determinant( detail::difference_box( s, a, p ), detail::difference_box( s, b, p ),
                                        detail::difference_box( s, c, p ), u, v );
        if ( const int f = det.certain_sign(); f != 0 ) return combine( f );
        return combine( detail::circle_determinant( exact_difference_coordinates( s, a, p ),
                                                    exact_difference_coordinates( s, b, p ),
                                                    exact_difference_coordinates( s, c, p ), u, v )
                            .sign() );
    }

    bool same_point( const point_store& s, index_t a, index_t b )
    {
        if ( a == b ) return true;
        if ( s.is_explicit( a ) && s.is_explicit( b ) ) return s.approx( a ) == s.approx( b );
        const exact_coordinates pa = s.exact( a ), pb = s.exact( b );
        return ( pa[ 0 ] - pb[ 0 ] ).is_zero() && ( pa[ 1 ] - pb[ 1 ] ).is_zero() && ( pa[ 2 ] - pb[ 2 ] ).is_zero();
    }
} // namespace tetramesh::geometry
