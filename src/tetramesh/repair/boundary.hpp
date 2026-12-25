#pragma once

#include "tetramesh/arrangement/working_surface.hpp"

#include <vector>

namespace tetramesh::repair
{
    using namespace arrangement;

    /// Of the marked triangles, keeps those between a space with a positive winding number
    /// and another, once each. The marked triangles must be closed surfaces, up to small
    /// holes.
    void keep_boundary( working_surface& s, const std::vector<char>& marked );
} // namespace tetramesh::repair
