#pragma once
// The parts of input triangles in a convex volume.

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/surface/outline.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <tetramesh/index.hpp>

#include <span>
#include <vector>

namespace tetramesh::surface
{
    /// The points x with dot( normal, x ) <= offset.
    struct half_space
    {
        geometry::point3d normal; ///< of length 1
        double offset;
    };
    /// The points in all half-spaces.
    using half_spaces = std::vector<half_space>;

    /// The input triangles that can reach into one of the volumes, in ascending order.
    [[nodiscard]] std::vector<index_t> triangles_near( const split_surface& surface,
                                                       std::span<const half_spaces> volumes );

    /// One loop per input triangle with a part in the volume.
    [[nodiscard]] std::vector<outline> clip_by_volume( const split_surface& surface, const half_spaces& volume );
} // namespace tetramesh::surface
