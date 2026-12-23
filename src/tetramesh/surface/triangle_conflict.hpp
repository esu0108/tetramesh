#pragma once

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <span>

namespace tetramesh::surface
{
    /// Whether two triangles of a surface meet beyond the vertices they share. Exact. They
    /// must not be degenerate.
    [[nodiscard]] bool triangles_conflict( const support::triple& t1, const support::triple& t2,
                                           std::span<const geometry::point3d> p );
} // namespace tetramesh::surface
