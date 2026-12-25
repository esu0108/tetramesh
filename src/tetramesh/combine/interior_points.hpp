#pragma once
// Points inside the spaces that a surface separates.

#include "tetramesh/arrangement/working_surface.hpp"
#include "tetramesh/combine/body_spaces.hpp"

#include <tetramesh/generate.hpp>

#include <optional>
#include <span>
#include <vector>

namespace tetramesh::combine
{
    using namespace arrangement;

    /// At least one point in each space with a region. `sides` of the surface are indices
    /// into the regions. Nothing if a space is too thin.
    [[nodiscard]] std::optional<std::vector<region_seed>> interior_points( const working_surface& s,
                                                                           std::span<const side_regions> regions,
                                                                           const body_spaces& spaces,
                                                                           unsigned threads );
} // namespace tetramesh::combine
