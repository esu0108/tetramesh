#pragma once
// The tetrahedra around an edge, and those that replace them if the edge is removed.

#include "tetramesh/constrained/kept_constraints.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <optional>
#include <vector>

namespace tetramesh::constrained
{
    /// An edge and the vertices around it, counterclockwise as seen from y. On the hull, the
    /// first and the last one are those of the hull faces at the edge.
    struct edge_ring
    {
        index_t x, y;
        std::vector<index_t> vertices;
        std::vector<index_t> tetrahedra;
        std::vector<index_t> ghosts; ///< none, or the two at an edge on the hull
    };

    /// t: a finite tetrahedron at the edge xy. Nothing if the edge or a face at it is kept.
    [[nodiscard]] std::optional<edge_ring> ring_around( const delaunay::triangulation& tr, const kept_constraints& kept,
                                                        index_t t, index_t x, index_t y );

    struct ring_replacement
    {
        std::vector<index_t> old;
        std::vector<std::array<index_t, 4>> now;
    };
    /// Without the edge, with as few new faces as possible for which crosses() is true. Nothing
    /// unless they are fewer than the old ones.
    [[nodiscard]] std::optional<ring_replacement> without_edge( const delaunay::triangulation& tr,
                                                                const edge_ring& ring,
                                                                support::function_ref<bool( const triple& )> crosses );
} // namespace tetramesh::constrained
