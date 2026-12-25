#pragma once
// Distances and overlaps in rounded arithmetic.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"

#include <array>

namespace tetramesh::geometry
{
    using triangle_corners = std::array<point3d, 3>;
    using tetrahedron_corners = std::array<point3d, 4>;

    /// Squared.
    [[nodiscard]] double triangle_distance2( const point3d& p, const point3d& a, const point3d& b, const point3d& c );

    /// The point of the triangle with that distance.
    [[nodiscard]] point3d nearest_in_triangle( const point3d& p, const point3d& a, const point3d& b, const point3d& c );

    /// Squared; 0 inside.
    [[nodiscard]] double tetrahedron_distance2( const point3d& p, const tetrahedron_corners& t );

    /// Squared; 0 inside.
    [[nodiscard]] double box_distance2( const point3d& p, const bounding_box& box );

    /// Touching counts.
    [[nodiscard]] bool tetrahedron_overlaps( const tetrahedron_corners& t, const bounding_box& box );

    /// Whether the distance is at most `distance`. The triangle may be a segment.
    [[nodiscard]] bool within_distance( const tetrahedron_corners& t, const triangle_corners& triangle,
                                        double distance );
} // namespace tetramesh::geometry
