#pragma once
// Joins triangles that should share vertices and edges.

#include "tetramesh/arrangement/working_surface.hpp"

#include <cstddef>

namespace tetramesh::arrangement
{
    /// Merges vertices with equal coordinates. Returns the number of vertices that are no
    /// longer used.
    std::size_t merge_equal_vertices( working_surface& s );

    /// Makes the x coordinates that differ by at most the distance equal, and so for y and z:
    /// planes along the axes that differ by rounding only become one.
    void align_coordinates( working_surface& s, double distance );

    /// Merges the vertices of open edges within the tolerance of each other if no edge
    /// connects them. Returns the number of vertices that are no longer used.
    std::size_t merge_open_vertices( working_surface& s, double tolerance );

    /// Removes triangles with a repeated vertex or without area, and copies: of triangles
    /// with the same vertices, one is kept. With `closed`, none is kept if they are the common
    /// face of two bodies: as many in both orientations, and the surface is closed without
    /// them. Returns the number of removed triangles.
    std::size_t remove_invalid_triangles( working_surface& s, bool closed );

    /// Splits open edges at vertices of other open edges on them, up to the tolerance
    /// away. Returns the number of splits.
    std::size_t split_open_edges( working_surface& s, double tolerance );

    struct join_counts
    {
        std::size_t merged_vertices = 0;
        std::size_t removed_triangles = 0;
        std::size_t split_edges = 0;
    };

    /// Joins what should share vertices and edges, with the functions above.
    join_counts join_edges( working_surface& s, double tolerance, bool closed );

    /// Splits each constraint segment that is no longer an edge of a triangle, at the vertices
    /// on it, up to the tolerance away.
    void split_segments( working_surface& s, double tolerance );
} // namespace tetramesh::arrangement
