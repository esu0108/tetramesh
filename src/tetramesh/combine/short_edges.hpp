#pragma once
// Removes the short edges that remain where the surfaces of bodies cut each other close to
// vertices.

#include "tetramesh/arrangement/working_surface.hpp"

namespace tetramesh::combine
{
    using namespace arrangement;

    /// Joins the ends of edges not longer than the tolerance: one of the two vertices moves onto
    /// the other one. No point of the surface moves further than the tolerance in all steps
    /// together. The lines where bodies meet, sharp edges and edges between surface ids stay
    /// lines; where they end, branch or turn sharply, no vertex moves. Surfaces do not begin to
    /// intersect. Triangles with different `sides` stay apart. The surface must be valid
    /// with validation_options::plc.
    void remove_short_edges( working_surface& s, double tolerance );
} // namespace tetramesh::combine
