#pragma once

#include "tetramesh/surface/outline.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <cstdint>
#include <vector>

namespace tetramesh::surface
{
    /// The outlines of the triangles with this surface id, without corners on straight parts
    /// unless the outlines of other ids branch off there. Common corners are the vertices of the
    /// surface.
    [[nodiscard]] std::vector<outline> read_outlines( const split_surface& surface, std::int32_t surface_id );
} // namespace tetramesh::surface
