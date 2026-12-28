#pragma once
// Splits the long edges of a mesh near their midpoint. Every tetrahedron around the edge
// becomes two; no Delaunay cavity is used, so the shapes stay as the metric wants them. A
// point on a segment or facet stays exactly on it.

#include <tetramesh/generate.hpp>

#include "tetramesh/editing/measure.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>
#include <span>

namespace tetramesh::remesh
{
    using namespace editing;

    struct split_options
    {
        /// The lengths to reach. Required.
        target_measure target;
        double max_length = 1.4142135623730951;
        /// Number of points at which to stop (0: no limit).
        std::size_t max_points = 0;
        /// The input triangles and the facet of each (empty: each its own).
        std::span<const index_t> triangles;
        std::span<const index_t> triangle_facets;
        support::progress_scope progress;
    };

    /// One pass over the edges longer than max_length, longest first. Returns the number
    /// of splits.
    [[nodiscard]] result<std::size_t> split_long_edges( constrained_mesh& mesh, const split_options& options,
                                                        anisotropy_statistics& stats );
} // namespace tetramesh::remesh
