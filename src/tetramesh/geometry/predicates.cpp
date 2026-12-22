#include "tetramesh/geometry/predicates.hpp"

#include "tetramesh/numeric/eft.hpp"
#include "tetramesh/numeric/expansion.hpp"

#include <cassert>
#include <cmath>

namespace tetramesh::geometry
{
    using numeric::epsilon;
    using numeric::expansion;

    namespace
    {
        // (k + 1) eps, with k the largest number of roundings in a term. Derivation:
        // docs/en/numerics.md.
        constexpr double orient2d_bound = 5.0 * epsilon;
        constexpr double orient3d_bound = 9.0 * epsilon;
        constexpr double incircle_bound = 12.0 * epsilon;
        constexpr double insphere_bound = 17.0 * epsilon;

        sign sign_of( const expansion& e ) noexcept
        {
            return static_cast<sign>( e.sign() );
        }

        std::optional<sign> certify( double det, double errbound ) noexcept
        {
            if ( det > errbound ) return sign::positive;
            if ( -det > errbound ) return sign::negative;
            // Then every term is zero.
            if ( errbound == 0.0 ) return sign::zero;
            return std::nullopt;
        }
    } // namespace

    bool in_guaranteed_range( double v ) noexcept
    {
        const double a = std::fabs( v );
        return v == 0.0 || ( a >= min_abs_nonzero_coordinate && a <= max_abs_coordinate );
    }

    bool in_guaranteed_range( const point2d& p ) noexcept
    {
        return in_guaranteed_range( p.x ) && in_guaranteed_range( p.y );
    }

    bool in_guaranteed_range( const point3d& p ) noexcept
    {
        return in_guaranteed_range( p[ 0 ] ) && in_guaranteed_range( p[ 1 ] ) && in_guaranteed_range( p[ 2 ] );
    }

    std::optional<sign> orient2d_filter( const point2d& a, const point2d& b, const point2d& c ) noexcept
    {
        const double detleft = ( a.x - c.x ) * ( b.y - c.y );
        const double detright = ( a.y - c.y ) * ( b.x - c.x );
        const double det = detleft - detright;
        const double permanent = std::fabs( detleft ) + std::fabs( detright );
        return certify( det, orient2d_bound * permanent );
    }

    sign orient2d_exact( const point2d& a, const point2d& b, const point2d& c )
    {
        const expansion acx = expansion::difference( a.x, c.x );
        const expansion acy = expansion::difference( a.y, c.y );
        const expansion bcx = expansion::difference( b.x, c.x );
        const expansion bcy = expansion::difference( b.y, c.y );
        return sign_of( acx * bcy - acy * bcx );
    }

    sign orient2d( const point2d& a, const point2d& b, const point2d& c )
    {
        assert( in_guaranteed_range( a ) && in_guaranteed_range( b ) && in_guaranteed_range( c ) );
        if ( const auto s = orient2d_filter( a, b, c ) ) return *s;
        return orient2d_exact( a, b, c );
    }

    // sign det[ b - a, c - a, d - a ] = -det[ a - d, b - d, c - d ]
    std::optional<sign> orient3d_filter( const point3d& a, const point3d& b, const point3d& c,
                                         const point3d& d ) noexcept
    {
        const double adx = a[ 0 ] - d[ 0 ], bdx = b[ 0 ] - d[ 0 ], cdx = c[ 0 ] - d[ 0 ];
        const double ady = a[ 1 ] - d[ 1 ], bdy = b[ 1 ] - d[ 1 ], cdy = c[ 1 ] - d[ 1 ];
        const double adz = a[ 2 ] - d[ 2 ], bdz = b[ 2 ] - d[ 2 ], cdz = c[ 2 ] - d[ 2 ];

        const double bdxcdy = bdx * cdy, cdxbdy = cdx * bdy;
        const double cdxady = cdx * ady, adxcdy = adx * cdy;
        const double adxbdy = adx * bdy, bdxady = bdx * ady;

        const double det = adz * ( bdxcdy - cdxbdy ) + bdz * ( cdxady - adxcdy ) + cdz * ( adxbdy - bdxady );
        const double permanent = ( std::fabs( bdxcdy ) + std::fabs( cdxbdy ) ) * std::fabs( adz ) +
                                 ( std::fabs( cdxady ) + std::fabs( adxcdy ) ) * std::fabs( bdz ) +
                                 ( std::fabs( adxbdy ) + std::fabs( bdxady ) ) * std::fabs( cdz );
        const auto s = certify( det, orient3d_bound * permanent );
        if ( !s ) return std::nullopt;
        return -*s;
    }

    sign orient3d_exact( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        const expansion adx = expansion::difference( a[ 0 ], d[ 0 ] );
        const expansion bdx = expansion::difference( b[ 0 ], d[ 0 ] );
        const expansion cdx = expansion::difference( c[ 0 ], d[ 0 ] );
        const expansion ady = expansion::difference( a[ 1 ], d[ 1 ] );
        const expansion bdy = expansion::difference( b[ 1 ], d[ 1 ] );
        const expansion cdy = expansion::difference( c[ 1 ], d[ 1 ] );
        const expansion adz = expansion::difference( a[ 2 ], d[ 2 ] );
        const expansion bdz = expansion::difference( b[ 2 ], d[ 2 ] );
        const expansion cdz = expansion::difference( c[ 2 ], d[ 2 ] );

        const expansion det =
            adz * ( bdx * cdy - cdx * bdy ) + bdz * ( cdx * ady - adx * cdy ) + cdz * ( adx * bdy - bdx * ady );
        return -sign_of( det );
    }

    sign orient3d( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        assert( in_guaranteed_range( a ) && in_guaranteed_range( b ) && in_guaranteed_range( c ) &&
                in_guaranteed_range( d ) );
        if ( const auto s = orient3d_filter( a, b, c, d ) ) return *s;
        return orient3d_exact( a, b, c, d );
    }

    // det of the rows ( a - d, |a - d|^2 ), ...
    std::optional<sign> incircle_filter( const point2d& a, const point2d& b, const point2d& c,
                                         const point2d& d ) noexcept
    {
        const double adx = a.x - d.x, bdx = b.x - d.x, cdx = c.x - d.x;
        const double ady = a.y - d.y, bdy = b.y - d.y, cdy = c.y - d.y;

        const double bdxcdy = bdx * cdy, cdxbdy = cdx * bdy;
        const double alift = adx * adx + ady * ady;
        const double cdxady = cdx * ady, adxcdy = adx * cdy;
        const double blift = bdx * bdx + bdy * bdy;
        const double adxbdy = adx * bdy, bdxady = bdx * ady;
        const double clift = cdx * cdx + cdy * cdy;

        const double det = alift * ( bdxcdy - cdxbdy ) + blift * ( cdxady - adxcdy ) + clift * ( adxbdy - bdxady );
        const double permanent = ( std::fabs( bdxcdy ) + std::fabs( cdxbdy ) ) * alift +
                                 ( std::fabs( cdxady ) + std::fabs( adxcdy ) ) * blift +
                                 ( std::fabs( adxbdy ) + std::fabs( bdxady ) ) * clift;
        return certify( det, incircle_bound * permanent );
    }

    sign incircle_exact( const point2d& a, const point2d& b, const point2d& c, const point2d& d )
    {
        const expansion adx = expansion::difference( a.x, d.x );
        const expansion bdx = expansion::difference( b.x, d.x );
        const expansion cdx = expansion::difference( c.x, d.x );
        const expansion ady = expansion::difference( a.y, d.y );
        const expansion bdy = expansion::difference( b.y, d.y );
        const expansion cdy = expansion::difference( c.y, d.y );

        const expansion alift = adx * adx + ady * ady;
        const expansion blift = bdx * bdx + bdy * bdy;
        const expansion clift = cdx * cdx + cdy * cdy;

        const expansion det =
            alift * ( bdx * cdy - cdx * bdy ) + blift * ( cdx * ady - adx * cdy ) + clift * ( adx * bdy - bdx * ady );
        return sign_of( det );
    }

    sign incircle( const point2d& a, const point2d& b, const point2d& c, const point2d& d )
    {
        assert( in_guaranteed_range( a ) && in_guaranteed_range( b ) && in_guaranteed_range( c ) &&
                in_guaranteed_range( d ) );
        if ( const auto s = incircle_filter( a, b, c, d ) ) return *s;
        return incircle_exact( a, b, c, d );
    }

    // -det of the rows ( a - e, |a - e|^2 ), ..., expanded by minors of the x and y
    // columns.
    std::optional<sign> insphere_filter( const point3d& a, const point3d& b, const point3d& c, const point3d& d,
                                         const point3d& e ) noexcept
    {
        const double aex = a[ 0 ] - e[ 0 ], bex = b[ 0 ] - e[ 0 ], cex = c[ 0 ] - e[ 0 ], dex = d[ 0 ] - e[ 0 ];
        const double aey = a[ 1 ] - e[ 1 ], bey = b[ 1 ] - e[ 1 ], cey = c[ 1 ] - e[ 1 ], dey = d[ 1 ] - e[ 1 ];
        const double aez = a[ 2 ] - e[ 2 ], bez = b[ 2 ] - e[ 2 ], cez = c[ 2 ] - e[ 2 ], dez = d[ 2 ] - e[ 2 ];

        const double aexbey = aex * bey, bexaey = bex * aey;
        const double bexcey = bex * cey, cexbey = cex * bey;
        const double cexdey = cex * dey, dexcey = dex * cey;
        const double dexaey = dex * aey, aexdey = aex * dey;
        const double aexcey = aex * cey, cexaey = cex * aey;
        const double bexdey = bex * dey, dexbey = dex * bey;

        const double ab = aexbey - bexaey;
        const double bc = bexcey - cexbey;
        const double cd = cexdey - dexcey;
        const double da = dexaey - aexdey;
        const double ac = aexcey - cexaey;
        const double bd = bexdey - dexbey;

        const double abc = aez * bc - bez * ac + cez * ab;
        const double bcd = bez * cd - cez * bd + dez * bc;
        const double cda = cez * da + dez * ac + aez * cd;
        const double dab = dez * ab + aez * bd + bez * da;

        const double alift = aex * aex + aey * aey + aez * aez;
        const double blift = bex * bex + bey * bey + bez * bez;
        const double clift = cex * cex + cey * cey + cez * cez;
        const double dlift = dex * dex + dey * dey + dez * dez;

        const double det = ( dlift * abc - clift * dab ) + ( blift * cda - alift * bcd );

        const double aezp = std::fabs( aez ), bezp = std::fabs( bez );
        const double cezp = std::fabs( cez ), dezp = std::fabs( dez );
        const double abp = std::fabs( aexbey ) + std::fabs( bexaey );
        const double bcp = std::fabs( bexcey ) + std::fabs( cexbey );
        const double cdp = std::fabs( cexdey ) + std::fabs( dexcey );
        const double dap = std::fabs( dexaey ) + std::fabs( aexdey );
        const double acp = std::fabs( aexcey ) + std::fabs( cexaey );
        const double bdp = std::fabs( bexdey ) + std::fabs( dexbey );
        const double permanent =
            ( dlift * ( aezp * bcp + bezp * acp + cezp * abp ) + clift * ( dezp * abp + aezp * bdp + bezp * dap ) ) +
            ( blift * ( cezp * dap + dezp * acp + aezp * cdp ) + alift * ( bezp * cdp + cezp * bdp + dezp * bcp ) );

        const auto s = certify( det, insphere_bound * permanent );
        if ( !s ) return std::nullopt;
        return -*s;
    }

    sign insphere_exact( const point3d& a, const point3d& b, const point3d& c, const point3d& d, const point3d& e )
    {
        const expansion aex = expansion::difference( a[ 0 ], e[ 0 ] );
        const expansion bex = expansion::difference( b[ 0 ], e[ 0 ] );
        const expansion cex = expansion::difference( c[ 0 ], e[ 0 ] );
        const expansion dex = expansion::difference( d[ 0 ], e[ 0 ] );
        const expansion aey = expansion::difference( a[ 1 ], e[ 1 ] );
        const expansion bey = expansion::difference( b[ 1 ], e[ 1 ] );
        const expansion cey = expansion::difference( c[ 1 ], e[ 1 ] );
        const expansion dey = expansion::difference( d[ 1 ], e[ 1 ] );
        const expansion aez = expansion::difference( a[ 2 ], e[ 2 ] );
        const expansion bez = expansion::difference( b[ 2 ], e[ 2 ] );
        const expansion cez = expansion::difference( c[ 2 ], e[ 2 ] );
        const expansion dez = expansion::difference( d[ 2 ], e[ 2 ] );

        const expansion ab = aex * bey - bex * aey;
        const expansion bc = bex * cey - cex * bey;
        const expansion cd = cex * dey - dex * cey;
        const expansion da = dex * aey - aex * dey;
        const expansion ac = aex * cey - cex * aey;
        const expansion bd = bex * dey - dex * bey;

        const expansion abc = aez * bc - bez * ac + cez * ab;
        const expansion bcd = bez * cd - cez * bd + dez * bc;
        const expansion cda = cez * da + dez * ac + aez * cd;
        const expansion dab = dez * ab + aez * bd + bez * da;

        const expansion alift = aex * aex + aey * aey + aez * aez;
        const expansion blift = bex * bex + bey * bey + bez * bez;
        const expansion clift = cex * cex + cey * cey + cez * cez;
        const expansion dlift = dex * dex + dey * dey + dez * dez;

        const expansion det = ( dlift * abc - clift * dab ) + ( blift * cda - alift * bcd );
        return -sign_of( det );
    }

    sign insphere( const point3d& a, const point3d& b, const point3d& c, const point3d& d, const point3d& e )
    {
        assert( in_guaranteed_range( a ) && in_guaranteed_range( b ) && in_guaranteed_range( c ) &&
                in_guaranteed_range( d ) && in_guaranteed_range( e ) );
        if ( const auto s = insphere_filter( a, b, c, d, e ) ) return *s;
        return insphere_exact( a, b, c, d, e );
    }
} // namespace tetramesh::geometry
