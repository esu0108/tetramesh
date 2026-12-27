#pragma once
// Makes the facets of the input unions of faces of the triangulation, by flips if possible
// (constrained_triangulation.hpp). The others are split by points that lie exactly on them.

#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <span>
#include <vector>

namespace tetramesh::constrained
{
    struct facet_recovery_options
    {
        /// 0: 8 * facets + 1024
        std::size_t max_steiner_points = 0;
        unsigned threads = 0; ///< 0: all hardware threads
        support::progress_scope progress;
    };

    struct facet_recovery_statistics
    {
        std::size_t facets = 0;
        std::size_t initially_missing = 0;
        std::size_t steiner_points = 0;
    };

    struct facet_recovery_result
    {
        /// The faces of the mesh that make up the facets, and the facet of each.
        std::vector<support::triple> faces;
        std::vector<index_t> face_facet;
        facet_recovery_statistics statistics;
    };

    /// facet_of_triangle: groups of triangles in one plane, with the same orientation, are one
    /// facet each. It is named by one of its triangles. Empty: each triangle is one.
    /// `segments`: the result of recover_segments() for the edges of the triangles, except
    /// those between two triangles of a facet that need not be edges of the triangulation.
    /// Errors: invalid_input (another edge without a segment), boundary_recovery_failure.
    [[nodiscard]] result<facet_recovery_result> recover_facets( delaunay::triangulation& tr,
                                                                std::span<const index_t> triangles,
                                                                std::span<const index_t> facet_of_triangle,
                                                                const segment_recovery_result& segments,
                                                                const facet_recovery_options& options = {} );
} // namespace tetramesh::constrained
