#pragma once
// Resolves self-intersections: splits the triangles where they meet, so that they share
// vertices and edges, and keeps only those that bound the space enclosed.

#include "tetramesh/repair/working_surface.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh::repair
{
    /// The pairs of triangles that meet beyond the vertices they share.
    [[nodiscard]] std::vector<std::array<index_t, 2>> find_intersections( const working_surface& s, unsigned threads );

    /// Per triangle: whether its piece, connected by vertices, has one of the triangles or an
    /// edge of more than two.
    [[nodiscard]] std::vector<char> pieces_with_contact( const working_surface& s,
                                                         const std::vector<index_t>& triangles );

    /// Splits the triangles of the pairs where they meet, and the parts again where the
    /// rounding of new points makes them meet. Points closer than the distance become one.
    /// `marked` is per triangle and gets entries for the new ones. Returns the number of
    /// pairs that are left.
    std::size_t split_intersections( working_surface& s, std::vector<std::array<index_t, 2>> pairs, double distance,
                                     std::vector<char>& marked, unsigned threads );

    /// Of the marked triangles, keeps those between a space with a positive winding number
    /// and another, once each. The marked triangles must be closed surfaces, up to small
    /// holes.
    void keep_boundary( working_surface& s, const std::vector<char>& marked );
} // namespace tetramesh::repair
