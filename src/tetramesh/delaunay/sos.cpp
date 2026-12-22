#include "tetramesh/delaunay/sos.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <numeric>

namespace tetramesh::delaunay
{
    namespace
    {
        sign from_int( int v )
        {
            return v > 0 ? sign::positive : ( v < 0 ? sign::negative : sign::zero );
        }

        // The largest id first: it has the dominant perturbation.
        template <std::size_t N>
        std::array<std::size_t, N> rows_by_priority( const std::array<index_t, N>& ids )
        {
            std::array<std::size_t, N> rows{};
            std::iota( rows.begin(), rows.end(), std::size_t{ 0 } );
            std::sort( rows.begin(), rows.end(),
                       [ & ]( std::size_t x, std::size_t y )
                       {
                           return ids[ x ] > ids[ y ];
                       } );
            return rows;
        }
    } // namespace

    sign insphere_sos( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e )
    {
        const sign base = geometry::insphere( s, a, b, c, d, e );
        if ( base != sign::zero ) return base;

        // insphere = -sign( D ), D = det of the rows ( x, y, z, w, 1 ). Its perturbation
        // is the sum of eps^k_r times the cofactor of w in row r, which is (-1)^r *
        // orient3d of the other rows.
        const std::array<index_t, 5> ids{ a, b, c, d, e };
        assert( a != b && a != c && a != d && a != e && b != c && b != d && b != e && c != d && c != e && d != e );
        for ( const std::size_t r : rows_by_priority( ids ) )
        {
            std::array<index_t, 4> q{};
            std::size_t k = 0;
            for ( std::size_t i = 0; i < 5; ++i )
                if ( i != r ) q[ k++ ] = ids[ i ];
            const int o = geometry::to_int( geometry::orient3d( s, q[ 0 ], q[ 1 ], q[ 2 ], q[ 3 ] ) );
            if ( o != 0 )
            {
                const int cof = ( r % 2 == 0 ) ? o : -o;
                return from_int( -cof );
            }
        }
        return sign::zero; // all coplanar
    }

    sign incircle_coplanar_sos( const point_store& s, index_t a, index_t b, index_t c, index_t p )
    {
        const sign base = geometry::incircle_coplanar( s, a, b, c, p );
        if ( base != sign::zero ) return base;

        const int axis = geometry::projection_axis( s, a, b, c );
        const int o2 = geometry::to_int( geometry::orient2d_dropped( s, a, b, c, axis ) );
        // The same with the rows ( u, v, w, 1 ) and orient2d.
        const std::array<index_t, 4> ids{ a, b, c, p };
        for ( const std::size_t r : rows_by_priority( ids ) )
        {
            std::array<index_t, 3> t{};
            std::size_t k = 0;
            for ( std::size_t i = 0; i < 4; ++i )
                if ( i != r ) t[ k++ ] = ids[ i ];
            const int o = geometry::to_int( geometry::orient2d_dropped( s, t[ 0 ], t[ 1 ], t[ 2 ], axis ) );
            if ( o != 0 )
            {
                const int cof = ( r % 2 == 0 ) ? o : -o;
                return from_int( cof * o2 );
            }
        }
        return sign::zero;
    }
} // namespace tetramesh::delaunay
