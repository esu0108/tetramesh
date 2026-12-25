#pragma once
// Where the outline of a marked part of a surface runs within the triangles of the input.

#include "tetramesh/surface/split_surface.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh::surface
{
    enum class corner_place : std::uint8_t
    {
        inside,
        on_edge,
        at_corner
    };

    struct outline_corner
    {
        triangle_position at;
        corner_place place = corner_place::inside;
        std::size_t index = 0;     ///< of the edge or corner of the input triangle
        bool along_volume = false; ///< the side to the next corner is one of a volume
        /// The same for a corner that outlines have in common; invalid_index if not known.
        index_t common = invalid_index;
    };
    using outline_loop = std::vector<outline_corner>;

    /// Of the marked part of an input triangle, which is to the left of the loops.
    struct outline
    {
        index_t source;
        std::vector<outline_loop> loops;
    };
} // namespace tetramesh::surface
