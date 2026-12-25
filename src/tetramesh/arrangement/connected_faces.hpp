#pragma once
// Parts of an arrangement of surfaces that lie between the same two spaces.

#include "tetramesh/arrangement/working_surface.hpp"
#include "tetramesh/geometry/point.hpp"

#include <functional>
#include <vector>

namespace tetramesh::arrangement
{
    /// Sets of triangles with the same orientation, connected by edges of exactly two triangles
    /// for which is_same( a, b ) is true. If the triangles are different and meet only at common
    /// vertices and edges, all of a set have the same spaces on their sides. The largest
    /// triangles come first: rounding matters least there.
    [[nodiscard]] std::vector<std::vector<index_t>>
    connected_faces( const std::vector<geometry::point3d>& points, const std::vector<triple>& triangles,
                     const std::function<bool( index_t, index_t )>& is_same );
} // namespace tetramesh::arrangement
