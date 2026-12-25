#pragma once
// Cuts the parts of a surface in convex volumes out of its triangles.

#include "tetramesh/surface/clip_by_volume.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::surface
{
    struct area
    {
        std::vector<half_spaces> volumes;
        std::int32_t surface_id;
    };

    /// Gives the part of the surface in any volume of an area its surface id, after splitting
    /// the triangles partly in it. Where areas overlap, the last one counts. tolerance: the
    /// outlines of the areas move by up to this much onto vertices and edges. Returns the first
    /// area without triangles; then the surface is not finished.
    [[nodiscard]] std::optional<std::size_t> mark_areas( split_surface& surface, std::span<const area> areas,
                                                         double tolerance );
} // namespace tetramesh::surface
