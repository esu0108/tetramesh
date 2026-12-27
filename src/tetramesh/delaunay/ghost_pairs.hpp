#pragma once
// Which ghosts are neighbors across an edge of the hull. Where bodies touch only at the edge,
// there are several gaps around it, each with two ghosts.

#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh::delaunay
{
    struct ghost_at_edge
    {
        index_t w; ///< the third vertex of its hull face
        /// Whether its gap begins at the hull face, for a turn around the edge ab (a < b) that goes
        /// from w to x if orient3d( a, b, w, x ) > 0.
        bool opens;
        index_t id; ///< for the caller
    };

    /// vertices: those of the ghost. face: the one that contains the edge and the infinite vertex.
    [[nodiscard]] ghost_at_edge ghost_seen_from_edge( const std::array<index_t, 4>& vertices, std::size_t face,
                                                      index_t id );

    /// Sorts the ghosts at the edge ab, a < b, so that 0 and 1, 2 and 3 and so on lie in the same
    /// gap. False if they do not bound gaps.
    [[nodiscard]] bool pair_across_gaps( const geometry::point_store& store, index_t a, index_t b,
                                         std::vector<ghost_at_edge>& ghosts );
} // namespace tetramesh::delaunay
