#pragma once
// Splits the triangles where bodies meet.

#include "tetramesh/arrangement/working_surface.hpp"

namespace tetramesh::combine
{
    using namespace arrangement;

    /// Splits the triangles where different bodies meet, so that they share vertices and edges,
    /// and have the same triangles in common parts of faces. Rounding may separate what
    /// touches; more than that counts as touching up to the gap. Returns the distance up to
    /// which points became one; 0 if no bodies meet, and then nothing changes.
    double split_bodies( working_surface& s, double gap, unsigned threads );
} // namespace tetramesh::combine
