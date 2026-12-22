#pragma once
// Exact reference predicates for points on segments and triangles, independent of the
// arithmetic of tetramesh.

#include "bigint.hpp"
#include "tetramesh/geometry/point.hpp"

namespace tetramesh::test
{
    struct dpoint
    {
        dyadic x, y, z;
    };

    inline dyadic dneg( const dyadic& a )
    {
        return { -a.mant, a.exp };
    }
    inline dyadic dsub( const dyadic& a, const dyadic& b )
    {
        return a + dneg( b );
    }

    inline dpoint to_dpoint( const geometry::point3d& p )
    {
        return { to_dyadic( p[ 0 ] ), to_dyadic( p[ 1 ] ), to_dyadic( p[ 2 ] ) };
    }

    /// a + t (b - a)
    inline dpoint lnc( const geometry::point3d& a, const geometry::point3d& b, double t )
    {
        const dyadic tt = to_dyadic( t );
        auto c = [ & ]( double av, double bv )
        {
            return to_dyadic( av ) + tt * dsub( to_dyadic( bv ), to_dyadic( av ) );
        };
        return { c( a[ 0 ], b[ 0 ] ), c( a[ 1 ], b[ 1 ] ), c( a[ 2 ], b[ 2 ] ) };
    }

    /// a + t (b - a) + s (c - a)
    inline dpoint facet_lnc( const geometry::point3d& a, const geometry::point3d& b, const geometry::point3d& c,
                             double t, double s )
    {
        const dyadic tt = to_dyadic( t ), ss = to_dyadic( s );
        auto f = [ & ]( double av, double bv, double cv )
        {
            return to_dyadic( av ) + tt * dsub( to_dyadic( bv ), to_dyadic( av ) ) +
                   ss * dsub( to_dyadic( cv ), to_dyadic( av ) );
        };
        return { f( a[ 0 ], b[ 0 ], c[ 0 ] ), f( a[ 1 ], b[ 1 ], c[ 1 ] ), f( a[ 2 ], b[ 2 ], c[ 2 ] ) };
    }

    inline const dyadic& coord( const dpoint& p, int k )
    {
        return k == 0 ? p.x : ( k == 1 ? p.y : p.z );
    }

    inline dyadic ddet2( const dyadic& a, const dyadic& b, const dyadic& c, const dyadic& d )
    {
        return dsub( a * d, b * c );
    }
    inline dyadic ddet3( const dyadic m[ 3 ][ 3 ] )
    {
        return dsub( m[ 0 ][ 0 ] * ddet2( m[ 1 ][ 1 ], m[ 1 ][ 2 ], m[ 2 ][ 1 ], m[ 2 ][ 2 ] ),
                     m[ 0 ][ 1 ] * ddet2( m[ 1 ][ 0 ], m[ 1 ][ 2 ], m[ 2 ][ 0 ], m[ 2 ][ 2 ] ) ) +
               m[ 0 ][ 2 ] * ddet2( m[ 1 ][ 0 ], m[ 1 ][ 1 ], m[ 2 ][ 0 ], m[ 2 ][ 1 ] );
    }

    /// sign det[ b - a, c - a, d - a ]
    inline int dref_orient3d( const dpoint& a, const dpoint& b, const dpoint& c, const dpoint& d )
    {
        dyadic m[ 3 ][ 3 ];
        const dpoint* r[ 3 ] = { &b, &c, &d };
        for ( int i = 0; i < 3; ++i )
            for ( int k = 0; k < 3; ++k ) m[ i ][ k ] = dsub( coord( *r[ i ], k ), coord( a, k ) );
        return ddet3( m ).mant.sign();
    }

    /// -sign det of the rows ( p_i - e, |p_i - e|^2 )
    inline int dref_insphere( const dpoint& a, const dpoint& b, const dpoint& c, const dpoint& d, const dpoint& e )
    {
        const dpoint* r[ 4 ] = { &a, &b, &c, &d };
        dyadic m[ 4 ][ 4 ];
        for ( int i = 0; i < 4; ++i )
        {
            dyadic lift;
            for ( int k = 0; k < 3; ++k )
            {
                m[ i ][ k ] = dsub( coord( *r[ i ], k ), coord( e, k ) );
                lift = lift + m[ i ][ k ] * m[ i ][ k ];
            }
            m[ i ][ 3 ] = lift;
        }
        dyadic sum;
        for ( int col = 0; col < 4; ++col )
        {
            dyadic minor[ 3 ][ 3 ];
            for ( int i = 1; i < 4; ++i )
            {
                int cc = 0;
                for ( int k = 0; k < 4; ++k )
                    if ( k != col ) minor[ i - 1 ][ cc++ ] = m[ i ][ k ];
            }
            const dyadic term = m[ 0 ][ col ] * ddet3( minor );
            sum = ( col % 2 == 0 ) ? sum + term : dsub( sum, term );
        }
        return -sum.mant.sign();
    }

    inline int dref_orient2d_dropped( const dpoint& a, const dpoint& b, const dpoint& c, int axis )
    {
        const int u = axis == 0 ? 1 : ( axis == 1 ? 2 : 0 );
        const int v = axis == 0 ? 2 : ( axis == 1 ? 0 : 1 );
        return ddet2( dsub( coord( b, u ), coord( a, u ) ), dsub( coord( b, v ), coord( a, v ) ),
                      dsub( coord( c, u ), coord( a, u ) ), dsub( coord( c, v ), coord( a, v ) ) )
            .mant.sign();
    }

    inline int dref_incircle_coplanar( const dpoint& a, const dpoint& b, const dpoint& c, const dpoint& p )
    {
        int axis = -1;
        int o2 = 0;
        for ( int ax = 2; ax >= 0; --ax )
        {
            o2 = dref_orient2d_dropped( a, b, c, ax );
            if ( o2 != 0 )
            {
                axis = ax;
                break;
            }
        }
        if ( axis < 0 ) return 0;
        const int u = axis == 0 ? 1 : ( axis == 1 ? 2 : 0 );
        const int v = axis == 0 ? 2 : ( axis == 1 ? 0 : 1 );
        dyadic m[ 3 ][ 3 ];
        const dpoint* rows[ 3 ] = { &a, &b, &c };
        for ( int i = 0; i < 3; ++i )
        {
            const dpoint& x = *rows[ i ];
            const dyadic dx = dsub( x.x, p.x ), dy = dsub( x.y, p.y ), dz = dsub( x.z, p.z );
            m[ i ][ 0 ] = dsub( coord( x, u ), coord( p, u ) );
            m[ i ][ 1 ] = dsub( coord( x, v ), coord( p, v ) );
            m[ i ][ 2 ] = dx * dx + dy * dy + dz * dz;
        }
        return ddet3( m ).mant.sign() * o2;
    }
} // namespace tetramesh::test
