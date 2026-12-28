#pragma once

#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <memory>
#include <span>

namespace tetramesh::surface
{
    /// The planes of triangles whose corners are about within the merge distance of them. A plane is
    /// found from a triangle to its neighbors, so that separate faces do not get the same one.
    /// nullptr if the triangles of each plane are exactly coplanar: then exact predicates find them as
    /// well. The merge distance decides only which triangles have a common plane.
    [[nodiscard]] std::shared_ptr<const geometry::common_planes>
    find_planes( const geometry::point_store& store, std::span<const index_t> triangles, double merge_distance );

    /// The merge distance for generate_options::coplanar_tolerance.
    [[nodiscard]] double to_merge_distance( std::span<const double> coordinates, double coplanar_tolerance );

    /// The input points, with the planes of the triangles if the merge distance is above 0.
    [[nodiscard]] geometry::point_store points_with_planes( const surface_mesh_view& input, double merge_distance );
} // namespace tetramesh::surface
