#pragma once
// Into how many parts a set of triangles falls.

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <span>
#include <unordered_map>

namespace tetramesh::surface
{
    struct connectivity
    {
        /// Per vertex: the groups of its triangles that are connected by edges at the vertex.
        std::unordered_map<index_t, std::size_t> fans;
        std::size_t pieces = 0;          ///< groups connected by edges
        std::size_t separate_pieces = 0; ///< groups connected by edges or vertices
    };

    /// Two triangles are connected by an edge if they have it in opposite directions.
    [[nodiscard]] connectivity connectivity_of( std::span<const std::array<index_t, 3>> triangles );
} // namespace tetramesh::surface
