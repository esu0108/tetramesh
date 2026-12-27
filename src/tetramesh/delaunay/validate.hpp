#pragma once

#include "tetramesh/delaunay/triangulation.hpp"

#include <string>

namespace tetramesh::delaunay
{
    struct check_result
    {
        bool ok = true;
        std::string message; ///< the first failure; empty if ok
        std::size_t finite_tetrahedra = 0;
        std::size_t ghost_tetrahedra = 0;
        std::size_t vertices = 0; ///< not with check_level::neighbors
    };

    enum class check_level
    {
        /// each tetrahedron with its neighbors: orientation, adjacency. Tetrahedra that are not
        /// neighbors may still overlap.
        neighbors,
        /// also: the tetrahedra around each edge form one ring, and those at each vertex are found
        domain,
        /// also: the tetrahedra fill a convex hull once
        structure,
        /// also: locally Delaunay, and every point is a vertex
        local,
        /// also: no vertex in any circumsphere, no overlap; for small inputs
        global,
    };

    /// threads: 0 for all hardware threads. The result does not depend on it.
    [[nodiscard]] check_result check_triangulation( const triangulation& tr, check_level level = check_level::local,
                                                    unsigned threads = 1 );
} // namespace tetramesh::delaunay
