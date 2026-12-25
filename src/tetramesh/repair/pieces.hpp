#pragma once
// Works on connected parts of the surface.

#include "tetramesh/arrangement/working_surface.hpp"

#include <cstddef>
#include <vector>

namespace tetramesh::repair
{
    using namespace arrangement;

    /// Removes parts with open edges that end at edges of 3, 5 and so on triangles and are
    /// the smallest there. Returns their number.
    std::size_t remove_flaps( working_surface& s );

    /// Removes the pieces, connected by vertices, with a bounding box diagonal below `size`.
    /// Returns their number.
    std::size_t remove_small_pieces( working_surface& s, double size );

    /// Gives neighbors the same orientation, that of the larger part of the area. Returns
    /// the number of flipped triangles.
    std::size_t orient( working_surface& s );

    /// Sets the body of each triangle: those connected by vertices are one.
    void find_bodies( working_surface& s );

    /// Moves the bodies without problems to a surface of their own: those that are closed,
    /// with neighbors of the same orientation and no triangle without area. The segments
    /// stay.
    [[nodiscard]] working_surface take_closed_bodies( working_surface& s );

    /// Turns the marked triangles so that the normals of each body point out.
    void turn_outward( working_surface& s, const std::vector<char>& marked );
} // namespace tetramesh::repair
