#pragma once
// Exact reference predicates from their definitions.

#include "bigint.hpp"
#include "tetramesh/geometry/point.hpp"

namespace tetramesh::test
{
    inline big_int det2( const big_int& a, const big_int& b, const big_int& c, const big_int& d )
    {
        return a * d - b * c;
    }

    inline big_int det3( const big_int m[ 3 ][ 3 ] )
    {
        return m[ 0 ][ 0 ] * det2( m[ 1 ][ 1 ], m[ 1 ][ 2 ], m[ 2 ][ 1 ], m[ 2 ][ 2 ] ) -
               m[ 0 ][ 1 ] * det2( m[ 1 ][ 0 ], m[ 1 ][ 2 ], m[ 2 ][ 0 ], m[ 2 ][ 2 ] ) +
               m[ 0 ][ 2 ] * det2( m[ 1 ][ 0 ], m[ 1 ][ 1 ], m[ 2 ][ 0 ], m[ 2 ][ 1 ] );
    }

    inline big_int det4( const big_int m[ 4 ][ 4 ] )
    {
        big_int sum;
        for ( int col = 0; col < 4; ++col )
        {
            big_int minor[ 3 ][ 3 ];
            for ( int r = 1; r < 4; ++r )
            {
                int cc = 0;
                for ( int c = 0; c < 4; ++c )
                {
                    if ( c == col ) continue;
                    minor[ r - 1 ][ cc++ ] = m[ r ][ c ];
                }
            }
            const big_int term = m[ 0 ][ col ] * det3( minor );
            sum = ( col % 2 == 0 ) ? sum + term : sum - term;
        }
        return sum;
    }

    /// sign det[ b - a, c - a ]
    inline int ref_orient2d( const geometry::point2d& a, const geometry::point2d& b, const geometry::point2d& c )
    {
        const auto v = to_common_scale( { a.x, a.y, b.x, b.y, c.x, c.y } );
        return det2( v[ 2 ] - v[ 0 ], v[ 3 ] - v[ 1 ], v[ 4 ] - v[ 0 ], v[ 5 ] - v[ 1 ] ).sign();
    }

    /// sign det[ b - a, c - a, d - a ]
    inline int ref_orient3d( const geometry::point3d& a, const geometry::point3d& b, const geometry::point3d& c,
                             const geometry::point3d& d )
    {
        const auto v = to_common_scale(
            { a[ 0 ], a[ 1 ], a[ 2 ], b[ 0 ], b[ 1 ], b[ 2 ], c[ 0 ], c[ 1 ], c[ 2 ], d[ 0 ], d[ 1 ], d[ 2 ] } );
        big_int m[ 3 ][ 3 ];
        for ( int r = 0; r < 3; ++r )
        {
            for ( int k = 0; k < 3; ++k )
            {
                m[ r ][ k ] = v[ static_cast<std::size_t>( 3 * ( r + 1 ) + k ) ] - v[ static_cast<std::size_t>( k ) ];
            }
        }
        return det3( m ).sign();
    }

    /// sign det of the rows ( p_i - d, |p_i - d|^2 )
    inline int ref_incircle( const geometry::point2d& a, const geometry::point2d& b, const geometry::point2d& c,
                             const geometry::point2d& d )
    {
        const auto v = to_common_scale( { a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y } );
        big_int m[ 3 ][ 3 ];
        for ( int r = 0; r < 3; ++r )
        {
            const big_int dx = v[ static_cast<std::size_t>( 2 * r ) ] - v[ 6 ];
            const big_int dy = v[ static_cast<std::size_t>( 2 * r + 1 ) ] - v[ 7 ];
            m[ r ][ 0 ] = dx;
            m[ r ][ 1 ] = dy;
            m[ r ][ 2 ] = dx * dx + dy * dy;
        }
        return det3( m ).sign();
    }

    /// -sign det of the rows ( p_i - e, |p_i - e|^2 )
    inline int ref_insphere( const geometry::point3d& a, const geometry::point3d& b, const geometry::point3d& c,
                             const geometry::point3d& d, const geometry::point3d& e )
    {
        const auto v = to_common_scale( { a[ 0 ], a[ 1 ], a[ 2 ], b[ 0 ], b[ 1 ], b[ 2 ], c[ 0 ], c[ 1 ], c[ 2 ],
                                          d[ 0 ], d[ 1 ], d[ 2 ], e[ 0 ], e[ 1 ], e[ 2 ] } );
        big_int m[ 4 ][ 4 ];
        for ( int r = 0; r < 4; ++r )
        {
            const big_int dx = v[ static_cast<std::size_t>( 3 * r ) ] - v[ 12 ];
            const big_int dy = v[ static_cast<std::size_t>( 3 * r + 1 ) ] - v[ 13 ];
            const big_int dz = v[ static_cast<std::size_t>( 3 * r + 2 ) ] - v[ 14 ];
            m[ r ][ 0 ] = dx;
            m[ r ][ 1 ] = dy;
            m[ r ][ 2 ] = dz;
            m[ r ][ 3 ] = dx * dx + dy * dy + dz * dz;
        }
        return -det4( m ).sign();
    }
} // namespace tetramesh::test
