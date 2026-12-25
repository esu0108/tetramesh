#pragma once
// Splits triangles where they meet, so that they share vertices and edges.

#include "tetramesh/arrangement/working_surface.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh::arrangement
{
    // Relative to the size of the surface. Coordinates that should be equal differ by a few
    // units in the last place, about 1e-16; those of computed points by more.
    constexpr double coordinate_rounding = 1e-13;
    constexpr double point_rounding = 1e-11;

    /// The pairs of triangles that meet beyond the vertices they share.
    [[nodiscard]] std::vector<std::array<index_t, 2>> find_intersections( const working_surface& s, unsigned threads );

    /// Splits the triangles of the pairs where they meet. Points closer than the distance become
    /// one. `marked`, if any, as for split_triangles(). Returns the number of triangles split.
    std::size_t split_pairs( working_surface& s, const std::vector<std::array<index_t, 2>>& pairs, double distance,
                             std::vector<char>* marked = nullptr );

    /// Splits the triangles of the pairs, and the parts again where the rounding of new points
    /// makes them meet. Returns the number of pairs that are left.
    std::size_t split_intersections( working_surface& s, std::vector<std::array<index_t, 2>> pairs, double distance,
                                     std::vector<char>& marked, unsigned threads );
} // namespace tetramesh::arrangement
