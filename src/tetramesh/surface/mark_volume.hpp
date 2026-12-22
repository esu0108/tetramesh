#pragma once
// Cuts the part of a surface in a convex volume out of its triangles.

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace tetramesh::surface
{
    /// The points x with dot( normal, x ) <= offset.
    struct half_space
    {
        geometry::point3d normal; ///< of length 1
        double offset;
    };

    /// Gives the part of the surface in all half-spaces this surface id, after splitting the
    /// triangles partly in them. tolerance: vertices this close to a side count as on it.
    /// Returns the number of triangles in that part.
    std::size_t mark_volume( split_surface& surface, std::span<const half_space> sides, double tolerance,
                             std::int32_t surface_id );
} // namespace tetramesh::surface
