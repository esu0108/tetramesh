#include "tetramesh/surface/triangle_conflict.hpp"

#include "tetramesh/geometry/intersection.hpp"

#include <algorithm>
#include <cstddef>

namespace tetramesh::surface
{
    namespace
    {
        int shared_vertex_count( const support::triple& a, const support::triple& b )
        {
            int n = 0;
            for ( index_t x : a ) n += ( x == b[ 0 ] || x == b[ 1 ] || x == b[ 2 ] ) ? 1 : 0;
            return n;
        }
    } // namespace

    bool triangles_conflict( const support::triple& t1, const support::triple& t2,
                             std::span<const geometry::point3d> p )
    {
        using namespace geometry;
        const int shared = shared_vertex_count( t1, t2 );
        if ( shared == 0 )
        {
            return triangles_intersect( p[ t1[ 0 ] ], p[ t1[ 1 ] ], p[ t1[ 2 ] ], p[ t2[ 0 ] ], p[ t2[ 1 ] ],
                                        p[ t2[ 2 ] ] );
        }
        if ( shared == 1 )
        {
            // Rotate both so that the shared vertex comes first.
            support::triple a = t1, b = t2;
            while ( !( a[ 0 ] == b[ 0 ] || a[ 0 ] == b[ 1 ] || a[ 0 ] == b[ 2 ] ) )
                std::rotate( a.begin(), a.begin() + 1, a.end() );
            while ( b[ 0 ] != a[ 0 ] ) std::rotate( b.begin(), b.begin() + 1, b.end() );
            return vertex_adjacent_triangles_intersect( p[ a[ 0 ] ], p[ a[ 1 ] ], p[ a[ 2 ] ], p[ b[ 1 ] ],
                                                        p[ b[ 2 ] ] );
        }
        if ( shared == 2 )
        {
            index_t u = invalid_index, w = invalid_index, x = invalid_index, y = invalid_index;
            for ( index_t v : t1 )
            {
                if ( v == t2[ 0 ] || v == t2[ 1 ] || v == t2[ 2 ] )
                {
                    ( u == invalid_index ? u : w ) = v;
                }
                else
                {
                    x = v;
                }
            }
            for ( index_t v : t2 )
            {
                if ( v != u && v != w ) y = v;
            }
            return edge_adjacent_triangles_overlap( p[ u ], p[ w ], p[ x ], p[ y ] );
        }
        return false; // reported as duplicate_triangle
    }

    bool segment_conflicts( const std::array<index_t, 2>& s, const support::triple& t,
                            std::span<const geometry::point3d> p )
    {
        const bool first = support::place_of( t, s[ 0 ] ) < 3, second = support::place_of( t, s[ 1 ] ) < 3;
        if ( first && second ) return false; // an edge of the triangle
        if ( !first && !second )
            return geometry::segment_intersects_triangle( p[ s[ 0 ] ], p[ s[ 1 ] ], p[ t[ 0 ] ], p[ t[ 1 ] ],
                                                          p[ t[ 2 ] ] );
        const index_t v = first ? s[ 0 ] : s[ 1 ], a = first ? s[ 1 ] : s[ 0 ];
        const std::size_t i = support::place_of( t, v );
        return geometry::segment_from_vertex_enters_triangle( p[ v ], p[ a ], p[ t[ ( i + 1 ) % 3 ] ],
                                                              p[ t[ ( i + 2 ) % 3 ] ] );
    }

    bool vertex_conflicts( index_t v, const support::triple& t, std::span<const geometry::point3d> p )
    {
        return support::place_of( t, v ) == 3 &&
               geometry::segment_intersects_triangle( p[ v ], p[ v ], p[ t[ 0 ] ], p[ t[ 1 ] ], p[ t[ 2 ] ] );
    }
} // namespace tetramesh::surface
