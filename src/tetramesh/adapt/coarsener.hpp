#pragma once
// Coarsening by edge contraction: a vertex is moved onto a neighbor. No point is created.
// Input points stay, and points on the surface go only along their segment or facet, so
// the boundary is kept exactly.

#include <tetramesh/generate.hpp>

#include "tetramesh/editing/measure.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>

namespace tetramesh::remesh
{
    using namespace editing;

    struct coarsen_options
    {
        /// The lengths to reach. Required.
        target_measure target;
        double min_edge_ratio = 0.5;
        /// 0: no limit. The limits may be exceeded where the replaced tetrahedra were as
        /// bad.
        double max_radius_edge_ratio = 2.0;
        double min_dihedral_deg = 5.0;
        std::size_t max_passes = 8;
        unsigned threads = 0;
        rounds::region_options regions{ .min_work = 2000 };
        std::size_t first_pass = 0; ///< gives each pass other regions
        support::progress_scope progress;
    };

    using coarsen_statistics = coarsening_statistics;

    /// Changes the mesh in place. Removed points stay in the store until
    /// constrained_mesh::compact().
    [[nodiscard]] result<coarsen_statistics> coarsen( constrained_mesh& mesh, const coarsen_options& options );
} // namespace tetramesh::remesh
