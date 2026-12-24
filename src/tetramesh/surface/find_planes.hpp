#pragma once

#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <memory>
#include <span>

namespace tetramesh::surface
{
    /// The planes of connected triangles whose corners are not farther from them than the merge
    /// tolerance. nullptr if these triangles are exactly coplanar: then exact predicates find them
    /// as well. The sign tolerance of the result is the merge tolerance, or less if neighbors that
    /// were not merged are almost coplanar.
    [[nodiscard]] std::shared_ptr<const geometry::common_planes>
    find_planes( const geometry::point_store& store, std::span<const index_t> triangles, double merge_tolerance );

    /// The input points, with the planes of the triangles if the merge tolerance is above 0.
    [[nodiscard]] geometry::point_store points_with_planes( const surface_mesh_view& input, double merge_tolerance );
} // namespace tetramesh::surface
