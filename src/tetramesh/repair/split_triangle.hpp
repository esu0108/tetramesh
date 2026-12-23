#pragma once

#include "tetramesh/repair/vertex_pool.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <array>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::repair
{
    /// The constrained Delaunay triangulation of a triangle with segments in it. With equal
    /// ends, a segment is a point. Adds vertices to the pool where segments cross; points
    /// within its distance of edges become vertices on them. Triangles with the same segments
    /// in a common part get the same triangles there. Nothing if rounding prevented it.
    [[nodiscard]] std::optional<std::vector<support::triple>>
    split_triangle( const std::vector<geometry::point3d>& points, vertex_pool& pool, const support::triple& triangle,
                    std::span<const std::array<index_t, 2>> segments );
} // namespace tetramesh::repair
