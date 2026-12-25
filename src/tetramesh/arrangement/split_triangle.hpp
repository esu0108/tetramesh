#pragma once

#include "tetramesh/arrangement/vertex_pool.hpp"
#include "tetramesh/arrangement/working_surface.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::arrangement
{
    /// The constrained Delaunay triangulation of a triangle with segments in it. With equal
    /// ends, a segment is a point. Adds vertices to the pool where segments cross; points
    /// within its distance of edges become vertices on them. Triangles with the same segments
    /// in a common part get the same triangles there. Nothing if rounding prevented it.
    [[nodiscard]] std::optional<std::vector<support::triple>>
    split_triangle( const std::vector<geometry::point3d>& points, vertex_pool& pool, const support::triple& triangle,
                    std::span<const std::array<index_t, 2>> segments );

    /// Splits each triangle at its segments. The first part takes its place, and the others are
    /// added. `marked`, if any, is per triangle and gets
    /// the entry of the triangle for each of them. Triangles for which rounding prevented it
    /// stay. Returns the number of triangles split.
    std::size_t split_triangles( working_surface& s, vertex_pool& pool,
                                 const std::vector<std::vector<std::array<index_t, 2>>>& segments,
                                 std::vector<char>* marked = nullptr );
} // namespace tetramesh::arrangement
