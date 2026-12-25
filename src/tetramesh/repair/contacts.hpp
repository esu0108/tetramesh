#pragma once
// Where parts of a surface meet others or themselves.

#include "tetramesh/arrangement/working_surface.hpp"

#include <array>
#include <vector>

namespace tetramesh::repair
{
    using namespace arrangement;

    /// The pieces of the surface that meet others or themselves are marked. In these,
    /// coordinates that differ only by rounding are made equal. No marks at all: there are
    /// no such pieces.
    struct contacts
    {
        working_surface surface;
        std::vector<std::array<index_t, 2>> intersections;
        std::vector<char> marked; // per triangle
    };

    /// size: that of the surface.
    [[nodiscard]] contacts find_contacts( const working_surface& s, double size, unsigned threads );
} // namespace tetramesh::repair
