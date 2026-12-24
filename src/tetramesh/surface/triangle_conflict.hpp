#pragma once

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <span>

namespace tetramesh::surface
{
    // Exact. The triangles must not be degenerate.

    /// Whether two triangles of a surface meet beyond the vertices they share.
    [[nodiscard]] bool triangles_conflict( const support::triple& t1, const support::triple& t2,
                                           std::span<const geometry::point3d> p );
    /// Whether a segment and a triangle meet beyond the vertices they share.
    [[nodiscard]] bool segment_conflicts( const std::array<index_t, 2>& s, const support::triple& t,
                                          std::span<const geometry::point3d> p );
    /// Whether v is on the triangle, but is none of its vertices.
    [[nodiscard]] bool vertex_conflicts( index_t v, const support::triple& t, std::span<const geometry::point3d> p );
} // namespace tetramesh::surface
