#pragma once

#include "tetramesh/geometry/distance.hpp"

#include <tetramesh/generate.hpp>

#include <array>
#include <cstdint>
#include <vector>

namespace tetramesh::sizing
{
    /// A triangle between two regions of a mesh.
    struct region_border
    {
        geometry::triangle_corners triangle;
        std::array<std::int32_t, 2> regions;
    };

    [[nodiscard]] std::vector<region_border> region_borders( const tet_mesh& mesh );
} // namespace tetramesh::sizing
