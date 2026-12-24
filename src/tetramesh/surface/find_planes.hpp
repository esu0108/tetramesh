#pragma once

#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <memory>
#include <span>

namespace tetramesh::surface
{
    /// The planes of connected triangles that are coplanar within the tolerance. nullptr if
    /// they all are exactly coplanar: then exact predicates find them as well.
    [[nodiscard]] std::shared_ptr<const geometry::common_planes>
    find_planes( const geometry::point_store& store, std::span<const index_t> triangles, double tolerance );

    /// The input points, with the planes of the triangles if the tolerance is above 0.
    [[nodiscard]] geometry::point_store points_with_planes( const surface_mesh_view& input, double tolerance );
} // namespace tetramesh::surface
