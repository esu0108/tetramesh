#include "tetramesh/geometry/point_store.hpp"

#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/tolerant_predicates.hpp"
#include "tetramesh/numeric/interval.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <initializer_list>

namespace tetramesh::geometry
{
    using numeric::expansion;
    using numeric::interval;

    namespace
    {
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

        // Exact u - v.
        exact_coordinates exact_difference_coordinates( const point_store& s, index_t u, index_t v )
        {
            const affine_form fu = s.form( u ), fv = s.form( v );
            const point3d& pu = s.approx( fu.base );
            const point3d& pv = s.approx( fv.base );
            exact_coordinates r{ expansion::difference( pu[ 0 ], pv[ 0 ] ), expansion::difference( pu[ 1 ], pv[ 1 ] ),
                                 expansion::difference( pu[ 2 ], pv[ 2 ] ) };
            const auto add_terms = [ &s, &r ]( const affine_form& f, bool negate )
            {
                const point3d& base = s.approx( f.base );
                for ( std::size_t k = 0; k < f.terms; ++k )
                {
                    const point3d& to = s.approx( f.to[ k ] );
                    const double w = negate ? -f.coef[ k ] : f.coef[ k ];
                    r[ 0 ] = r[ 0 ] + expansion::difference( to[ 0 ], base[ 0 ] ).scaled( w );
                    r[ 1 ] = r[ 1 ] + expansion::difference( to[ 1 ], base[ 1 ] ).scaled( w );
                    r[ 2 ] = r[ 2 ] + expansion::difference( to[ 2 ], base[ 2 ] ).scaled( w );
                }
            };
            add_terms( fu, false );
            add_terms( fv, true );
            for ( auto& x : r ) x = x.compressed();
            return r;
        }

        const interval& tidied( const interval& x ) noexcept
        {
            return x;
        }
        // Keeps products of it short.
        expansion tidied( const expansion& x )
        {
            return x.compressed();
        }
        expansion square( const expansion& x )
        {
            return x * x;
        }

        // Rows a - d, b - d, c - d. Opposite in sign to orient3d.
        template <typename T>
        T orient3d_determinant( const std::array<T, 3>& ad, const std::array<T, 3>& bd, const std::array<T, 3>& cd )
        {
            const auto& [ adx, ady, adz ] = ad;
            const auto& [ bdx, bdy, bdz ] = bd;
            const auto& [ cdx, cdy, cdz ] = cd;
            return adz * ( bdx * cdy - cdx * bdy ) + bdz * ( cdx * ady - adx * cdy ) + cdz * ( adx * bdy - bdx * ady );
        }

        // Rows a - e, b - e, c - e, d - e. Opposite in sign to insphere.
        template <typename T>
        T insphere_determinant( const std::array<T, 3>& ae, const std::array<T, 3>& be, const std::array<T, 3>& ce,
                                const std::array<T, 3>& de )
        {
            const auto& [ aex, aey, aez ] = ae;
            const auto& [ bex, bey, bez ] = be;
            const auto& [ cex, cey, cez ] = ce;
            const auto& [ dex, dey, dez ] = de;

            const T ab = tidied( aex * bey - bex * aey );
            const T bc = tidied( bex * cey - cex * bey );
            const T cd = tidied( cex * dey - dex * cey );
            const T da = tidied( dex * aey - aex * dey );
            const T ac = tidied( aex * cey - cex * aey );
            const T bd = tidied( bex * dey - dex * bey );

            const T abc = tidied( aez * bc - bez * ac + cez * ab );
            const T bcd = tidied( bez * cd - cez * bd + dez * bc );
            const T cda = tidied( cez * da + dez * ac + aez * cd );
            const T dab = tidied( dez * ab + aez * bd + bez * da );

            const T alift = tidied( square( aex ) + square( aey ) + square( aez ) );
            const T blift = tidied( square( bex ) + square( bey ) + square( bez ) );
            const T clift = tidied( square( cex ) + square( cey ) + square( cez ) );
            const T dlift = tidied( square( dex ) + square( dey ) + square( dez ) );

            return ( dlift * abc - clift * dab ) + ( blift * cda - alift * bcd );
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
            constexpr double unit_roundoff = 0x1p-53;

            struct fdiff
            {
                double v;
                double e; // error bound
            };

            fdiff rounded_difference( const point_store& s, index_t u, index_t w, std::size_t axis ) noexcept
            {
                const double d = s.approx( u )[ axis ] - s.approx( w )[ axis ];
                return { d, ( s.approx_error( u ) + s.approx_error( w ) + 2.0 * unit_roundoff * std::fabs( d ) ) *
                                ( 1.0 + 4.0 * unit_roundoff ) };
            }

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

            // The largest |xt| and e of all differences.
            struct largest_difference
            {
                double v = 0;
                double e = 0;

                void include( const fdiff& x ) noexcept
                {
                    v = std::max( v, std::fabs( x.v ) );
                    e = std::max( e, x.e );
                }
            };

            // The same with a simpler bound. P is a sum of n products of k differences, so with
            // the largest values v and e in place of all, P(|xt| + e) - P(|xt|) <=
            // n k e (v + e)^(k-1) and P(|xt|) <= n (v + e)^k.
            template <int K>
            int certify_quickly( double det, const largest_difference& x, double n, double theta ) noexcept
            {
                const double w = x.v + x.e;
                double power = n; // n w^(k-1)
                for ( int i = 1; i < K; ++i ) power *= w;
                const double bound = power * ( K * x.e + theta * w ) * ( 1.0 + 32.0 * unit_roundoff );
                if ( !std::isfinite( det ) || !std::isfinite( bound ) || power * w < 0x1p-900 ) return 0;
                if ( det > bound ) return 1;
                if ( -det > bound ) return -1;
                return 0;
            }
        } // namespace

        int orient3d_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d ) noexcept
        {
            fdiff x[ 3 ][ 3 ];
            std::array<std::array<double, 3>, 3> rows{};
            largest_difference largest;
            const index_t p[ 3 ] = { a, b, c };
            for ( std::size_t i = 0; i < 3; ++i )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    x[ i ][ k ] = rounded_difference( s, p[ i ], d, k );
                    rows[ i ][ k ] = x[ i ][ k ].v;
                    largest.include( x[ i ][ k ] );
                }
            const double det = orient3d_determinant( rows[ 0 ], rows[ 1 ], rows[ 2 ] );
            constexpr double theta = 8.0 * unit_roundoff;
            if ( const int quick = certify_quickly<3>( det, largest, 6, theta ); quick != 0 ) return -quick;
            auto perm = [ & ]( double grow )
            {
                auto m = [ & ]( std::size_t i, std::size_t k )
                {
                    return std::fabs( x[ i ][ k ].v ) + grow * x[ i ][ k ].e;
                };
                return m( 0, 2 ) * ( m( 1, 0 ) * m( 2, 1 ) + m( 2, 0 ) * m( 1, 1 ) ) +
                       m( 1, 2 ) * ( m( 2, 0 ) * m( 0, 1 ) + m( 0, 0 ) * m( 2, 1 ) ) +
                       m( 2, 2 ) * ( m( 0, 0 ) * m( 1, 1 ) + m( 1, 0 ) * m( 0, 1 ) );
            };
            return -certify_rounded( det, perm( 1.0 ), perm( 0.0 ), theta );
        }

        int insphere_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e ) noexcept
        {
            fdiff x[ 4 ][ 3 ];
            largest_difference largest;
            const index_t p[ 4 ] = { a, b, c, d };
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    x[ i ][ k ] = rounded_difference( s, p[ i ], e, k );
                    largest.include( x[ i ][ k ] );
                }
            // D, or P if `absolute`.
            auto eval = [ & ]( bool absolute, double grow )
            {
                auto m = [ & ]( std::size_t i, std::size_t k )
                {
                    return absolute ? std::fabs( x[ i ][ k ].v ) + grow * x[ i ][ k ].e : x[ i ][ k ].v;
                };
                const double sg = absolute ? 1.0 : -1.0;
                const double aex = m( 0, 0 ), aey = m( 0, 1 ), aez = m( 0, 2 );
                const double bex = m( 1, 0 ), bey = m( 1, 1 ), bez = m( 1, 2 );
                const double cex = m( 2, 0 ), cey = m( 2, 1 ), cez = m( 2, 2 );
                const double dex = m( 3, 0 ), dey = m( 3, 1 ), dez = m( 3, 2 );
                const double ab = aex * bey + sg * ( bex * aey );
                const double bc = bex * cey + sg * ( cex * bey );
                const double cd = cex * dey + sg * ( dex * cey );
                const double da = dex * aey + sg * ( aex * dey );
                const double ac = aex * cey + sg * ( cex * aey );
                const double bd = bex * dey + sg * ( dex * bey );
                const double abc = aez * bc + sg * ( bez * ac ) + cez * ab;
                const double bcd = bez * cd + sg * ( cez * bd ) + dez * bc;
                const double cda = cez * da + dez * ac + aez * cd;
                const double dab = dez * ab + aez * bd + bez * da;
                const double alift = aex * aex + aey * aey + aez * aez;
                const double blift = bex * bex + bey * bey + bez * bez;
                const double clift = cex * cex + cey * cey + cez * cez;
                const double dlift = dex * dex + dey * dey + dez * dez;
                return ( dlift * abc + sg * ( clift * dab ) ) + ( blift * cda + sg * ( alift * bcd ) );
            };
            const double det = eval( false, 0.0 );
            constexpr double theta = 16.0 * unit_roundoff;
            if ( const int quick = certify_quickly<5>( det, largest, 72, theta ); quick != 0 ) return -quick;
            return -certify_rounded( det, eval( true, 1.0 ), eval( true, 0.0 ), theta );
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
        if ( s.has_planes() && detail::nearly_coplanar( s, a, b, c, d ) ) return sign::zero;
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
        if ( s.has_planes() )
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
        if ( s.has_planes() && detail::nearly_cocircular( s, a, b, c, p, u, v ) ) return sign::zero;
        const int o2 = static_cast<int>( orient2d_dropped( s, a, b, c, axis ) );
        const auto combine = [ o2 ]( int det_sign )
        {
            const int r = det_sign * o2;
            return r > 0 ? sign::positive : ( r < 0 ? sign::negative : sign::zero );
        };
        // Rows ( du, dv, |x - p|^2 ), with the length in 3D.
        {
            const coordinate_box da = detail::difference_box( s, a, p ), db = detail::difference_box( s, b, p ),
                                 dc = detail::difference_box( s, c, p );
            const auto lift = []( const coordinate_box& d )
            {
                return numeric::square( d[ 0 ] ) + numeric::square( d[ 1 ] ) + numeric::square( d[ 2 ] );
            };
            const interval aw = lift( da ), bw = lift( db ), cw = lift( dc );
            const interval det = da[ u ] * ( db[ v ] * cw - bw * dc[ v ] ) - da[ v ] * ( db[ u ] * cw - bw * dc[ u ] ) +
                                 aw * ( db[ u ] * dc[ v ] - db[ v ] * dc[ u ] );
            if ( const int f = det.certain_sign(); f != 0 ) return combine( f );
        }
        const exact_coordinates da = exact_difference_coordinates( s, a, p );
        const exact_coordinates db = exact_difference_coordinates( s, b, p );
        const exact_coordinates dc = exact_difference_coordinates( s, c, p );
        const auto lift = []( const exact_coordinates& d )
        {
            return d[ 0 ] * d[ 0 ] + d[ 1 ] * d[ 1 ] + d[ 2 ] * d[ 2 ];
        };
        const expansion aw = lift( da ), bw = lift( db ), cw = lift( dc );
        const expansion det = da[ u ] * ( db[ v ] * cw - bw * dc[ v ] ) - da[ v ] * ( db[ u ] * cw - bw * dc[ u ] ) +
                              aw * ( db[ u ] * dc[ v ] - db[ v ] * dc[ u ] );
        return combine( det.sign() );
    }

    bool same_point( const point_store& s, index_t a, index_t b )
    {
        if ( a == b ) return true;
        if ( s.is_explicit( a ) && s.is_explicit( b ) ) return s.approx( a ) == s.approx( b );
        const exact_coordinates pa = s.exact( a ), pb = s.exact( b );
        return ( pa[ 0 ] - pb[ 0 ] ).is_zero() && ( pa[ 1 ] - pb[ 1 ] ).is_zero() && ( pa[ 2 ] - pb[ 2 ] ).is_zero();
    }
} // namespace tetramesh::geometry
