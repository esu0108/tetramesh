#include "tetramesh/geometry/intersection.hpp"

#include "tetramesh/geometry/location.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/projection.hpp"

#include <cassert>

namespace tetramesh::geometry
{
    namespace
    {
        template <class P>
        const P& lex_min( const P& a, const P& b )
        {
            return lex_less( b, a ) ? b : a;
        }
        template <class P>
        const P& lex_max( const P& a, const P& b )
        {
            return lex_less( a, b ) ? b : a;
        }

        // Collinear segments, compared in lexicographic order.
        template <class P>
        bool collinear_overlap( const P& p1, const P& p2, const P& q1, const P& q2 )
        {
            const P& lo = lex_max( lex_min( p1, p2 ), lex_min( q1, q2 ) );
            const P& hi = lex_min( lex_max( p1, p2 ), lex_max( q1, q2 ) );
            return !lex_less( hi, lo );
        }

        bool mixed( sign a, sign b )
        {
            return ( a == sign::positive && b == sign::negative ) || ( a == sign::negative && b == sign::positive );
        }
    } // namespace

    bool segments_intersect( const point2d& p1, const point2d& p2, const point2d& q1, const point2d& q2 )
    {
        const sign o1 = orient2d( p1, p2, q1 );
        const sign o2 = orient2d( p1, p2, q2 );
        const sign o3 = orient2d( q1, q2, p1 );
        const sign o4 = orient2d( q1, q2, p2 );
        if ( ( o1 == o2 && o1 != sign::zero ) || ( o3 == o4 && o3 != sign::zero ) ) return false;
        if ( o1 == sign::zero && o2 == sign::zero && o3 == sign::zero && o4 == sign::zero )
        {
            return collinear_overlap( p1, p2, q1, q2 );
        }
        return true;
    }

    bool segments_intersect( const point3d& p1, const point3d& p2, const point3d& q1, const point3d& q2 )
    {
        if ( orient3d( p1, p2, q1, q2 ) != sign::zero ) return false;
        // Coplanar: solve in a projection.
        int axis = projection_axis( p1, p2, q1 );
        if ( axis < 0 ) axis = projection_axis( p1, p2, q2 );
        if ( axis < 0 ) axis = projection_axis( q1, q2, p1 );
        if ( axis < 0 ) axis = projection_axis( q1, q2, p2 );
        if ( axis < 0 ) return collinear_overlap( p1, p2, q1, q2 ); // all collinear
        return segments_intersect( drop_axis( p1, axis ), drop_axis( p2, axis ), drop_axis( q1, axis ),
                                   drop_axis( q2, axis ) );
    }

    bool segment_intersects_triangle( const point3d& p, const point3d& q, const point3d& a, const point3d& b,
                                      const point3d& c )
    {
        const sign sp = orient3d( a, b, c, p );
        const sign sq = orient3d( a, b, c, q );
        if ( sp == sq && sp != sign::zero ) return false;

        if ( sp == sign::zero && sq == sign::zero )
        {
            // Coplanar.
            const int axis = projection_axis( a, b, c );
            assert( axis >= 0 && "degenerate triangle" );
            const point2d p2 = drop_axis( p, axis ), q2 = drop_axis( q, axis );
            const point2d a2 = drop_axis( a, axis ), b2 = drop_axis( b, axis ), c2 = drop_axis( c, axis );
            return locate_in_triangle( p2, a2, b2, c2 ).inside || locate_in_triangle( q2, a2, b2, c2 ).inside ||
                   segments_intersect( p2, q2, a2, b2 ) || segments_intersect( p2, q2, b2, c2 ) ||
                   segments_intersect( p2, q2, c2, a2 );
        }

        // The segment meets the plane in one point. It is in the triangle iff these
        // orientations do not have mixed signs.
        const sign o1 = orient3d( p, q, a, b );
        const sign o2 = orient3d( p, q, b, c );
        const sign o3 = orient3d( p, q, c, a );
        return !( mixed( o1, o2 ) || mixed( o2, o3 ) || mixed( o1, o3 ) );
    }

    bool triangles_intersect( const point3d& a0, const point3d& a1, const point3d& a2, const point3d& b0,
                              const point3d& b1, const point3d& b2 )
    {
        // Some edge of one triangle meets the other.
        return segment_intersects_triangle( a0, a1, b0, b1, b2 ) || segment_intersects_triangle( a1, a2, b0, b1, b2 ) ||
               segment_intersects_triangle( a2, a0, b0, b1, b2 ) || segment_intersects_triangle( b0, b1, a0, a1, a2 ) ||
               segment_intersects_triangle( b1, b2, a0, a1, a2 ) || segment_intersects_triangle( b2, b0, a0, a1, a2 );
    }

    bool tetrahedra_intersect( const point3d ( &a )[ 4 ], const point3d ( &b )[ 4 ] )
    {
        static constexpr int faces[ 4 ][ 3 ] = { { 1, 2, 3 }, { 0, 3, 2 }, { 0, 1, 3 }, { 0, 2, 1 } };
        for ( const auto& fa : faces )
        {
            for ( const auto& fb : faces )
            {
                if ( triangles_intersect( a[ fa[ 0 ] ], a[ fa[ 1 ] ], a[ fa[ 2 ] ], b[ fb[ 0 ] ], b[ fb[ 1 ] ],
                                          b[ fb[ 2 ] ] ) )
                {
                    return true;
                }
            }
        }
        // No boundaries meet: one contains the other, or they are apart.
        return locate_in_tetrahedron( a[ 0 ], b[ 0 ], b[ 1 ], b[ 2 ], b[ 3 ] ).inside ||
               locate_in_tetrahedron( b[ 0 ], a[ 0 ], a[ 1 ], a[ 2 ], a[ 3 ] ).inside;
    }

    bool segment_from_vertex_enters_triangle( const point3d& v, const point3d& a, const point3d& c, const point3d& d )
    {
        if ( orient3d( v, c, d, a ) != sign::zero ) return false; // meets the plane only at v
        const int axis = projection_axis( v, c, d );
        assert( axis >= 0 && "degenerate triangle" );
        const point2d v2 = drop_axis( v, axis ), a2 = drop_axis( a, axis );
        const point2d c2 = drop_axis( c, axis ), d2 = drop_axis( d, axis );
        const sign s = orient2d( v2, c2, d2 );
        // a is in the wedge at v between c and d.
        const sign o1 = orient2d( v2, c2, a2 );
        const sign o2 = orient2d( v2, d2, a2 );
        return ( o1 == s || o1 == sign::zero ) && ( o2 == -s || o2 == sign::zero );
    }

    bool edge_adjacent_triangles_overlap( const point3d& u, const point3d& w, const point3d& x, const point3d& y )
    {
        // Not coplanar: they meet only in the shared edge.
        if ( orient3d( u, w, x, y ) != sign::zero ) return false;
        const int axis = projection_axis( u, w, x );
        assert( axis >= 0 && "degenerate triangle" );
        const point2d u2 = drop_axis( u, axis ), w2 = drop_axis( w, axis );
        return orient2d( u2, w2, drop_axis( x, axis ) ) == orient2d( u2, w2, drop_axis( y, axis ) );
    }

    bool vertex_adjacent_triangles_intersect( const point3d& v, const point3d& a, const point3d& b, const point3d& c,
                                              const point3d& d )
    {
        return segment_intersects_triangle( a, b, v, c, d ) || segment_intersects_triangle( c, d, v, a, b ) ||
               segment_from_vertex_enters_triangle( v, a, c, d ) || segment_from_vertex_enters_triangle( v, b, c, d ) ||
               segment_from_vertex_enters_triangle( v, c, a, b ) || segment_from_vertex_enters_triangle( v, d, a, b );
    }
} // namespace tetramesh::geometry
