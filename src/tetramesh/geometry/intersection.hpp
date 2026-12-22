#pragma once
// Exact intersection tests of closed primitives: touching counts. Triangles and
// tetrahedra must not be degenerate; segments may be.

#include "tetramesh/geometry/point.hpp"

namespace tetramesh::geometry
{
    [[nodiscard]] bool segments_intersect( const point2d& p1, const point2d& p2, const point2d& q1, const point2d& q2 );

    [[nodiscard]] bool segments_intersect( const point3d& p1, const point3d& p2, const point3d& q1, const point3d& q2 );

    [[nodiscard]] bool segment_intersects_triangle( const point3d& p, const point3d& q, const point3d& a,
                                                    const point3d& b, const point3d& c );

    [[nodiscard]] bool triangles_intersect( const point3d& a0, const point3d& a1, const point3d& a2, const point3d& b0,
                                            const point3d& b1, const point3d& b2 );

    [[nodiscard]] bool tetrahedra_intersect( const point3d ( &a )[ 4 ], const point3d ( &b )[ 4 ] );

    /// Whether the segment from v to a meets triangle ( v, c, d ) anywhere but at v.
    [[nodiscard]] bool segment_from_vertex_enters_triangle( const point3d& v, const point3d& a, const point3d& c,
                                                            const point3d& d );

    /// Whether the triangles ( u, w, x ) and ( u, w, y ) meet anywhere but at the edge
    /// uw.
    [[nodiscard]] bool edge_adjacent_triangles_overlap( const point3d& u, const point3d& w, const point3d& x,
                                                        const point3d& y );

    /// Whether the triangles ( v, a, b ) and ( v, c, d ) meet anywhere but at v.
    [[nodiscard]] bool vertex_adjacent_triangles_intersect( const point3d& v, const point3d& a, const point3d& b,
                                                            const point3d& c, const point3d& d );
} // namespace tetramesh::geometry
