#pragma once

#include "tetramesh/arrangement/working_surface.hpp"

#include <cstddef>
#include <cstdint>

namespace tetramesh::repair
{
    using namespace arrangement;

    struct hole_counts
    {
        std::size_t filled = 0;
        std::size_t left = 0;
    };

    /// Closes the loops of open edges with triangles between their vertices, of the smallest
    /// area. Neighbors must have the same orientation. may_meet: also with triangles that
    /// meet the surface or each other; otherwise such a hole is left.
    hole_counts fill_holes( working_surface& s, std::int32_t surface_id, bool may_meet );
} // namespace tetramesh::repair
