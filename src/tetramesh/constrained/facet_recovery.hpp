#pragma once
// Facet recovery after Si & Gaertner 2005 (doi:10.1007/3-540-29090-7_9) and Diazzi et al.
// 2023 (arXiv:2309.09805). The tetrahedra pierced by a missing facet are removed, and
// each side of its plane is filled by constrained Delaunay gift-wrapping. If that fails,
// the cavity is expanded. Expansions across the facet plane are not implemented; such a
// facet is reported as an error.

#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <span>
#include <vector>

namespace tetramesh::constrained
{
    struct facet_recovery_options
    {
        std::size_t max_expansions_per_facet = 256;
        unsigned threads = 0; ///< 0: all hardware threads
        support::progress_scope progress;
    };

    struct facet_recovery_statistics
    {
        std::size_t facets = 0;
        std::size_t initially_missing = 0;
        std::size_t cavities = 0;
        std::size_t expansions = 0;
        std::size_t max_cavity_tetrahedra = 0;
        std::size_t cavities_with_walls = 0; ///< cavities with faces of earlier facets
    };

    struct facet_recovery_result
    {
        /// The faces of the mesh that make up the facets, and the input triangle of each.
        std::vector<support::triple> faces;
        std::vector<index_t> face_facet;
        facet_recovery_statistics statistics;
    };

    /// `segments`: the result of recover_segments() for the edges of the triangles.
    /// Errors: boundary_recovery_failure, internal_error.
    [[nodiscard]] result<facet_recovery_result> recover_facets( delaunay::triangulation& tr,
                                                                std::span<const index_t> triangles,
                                                                const segment_recovery_result& segments,
                                                                const facet_recovery_options& options = {} );
} // namespace tetramesh::constrained
