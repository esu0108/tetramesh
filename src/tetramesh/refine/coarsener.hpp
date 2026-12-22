#pragma once
// Coarsening by edge contraction: a vertex is moved onto a neighbor. No point is created.
// Input points stay, and points on the surface go only along their segment or facet, so
// the boundary is kept exactly.

#include <tetramesh/generate.hpp>

#include "tetramesh/refine/measure.hpp"
#include "tetramesh/refine/working_mesh.hpp"

#include <cstddef>

namespace tetramesh::refine
{
    struct coarsen_options
    {
        /// Must have lengths.
        target_measure target;
        double min_edge_ratio = 0.5;
        /// 0: no limit. The limits may be exceeded where the replaced tetrahedra were as
        /// bad.
        double max_radius_edge_ratio = 2.0;
        double min_dihedral_deg = 5.0;
        std::size_t max_passes = 8;
        unsigned threads = 0;
        /// Parallel regions (0: automatic, 1: sequential). The result depends on it.
        std::size_t regions = 0;
        std::size_t min_candidates_per_region = 2000;
        std::size_t first_pass = 0; ///< gives each pass other regions
    };

    using coarsen_statistics = coarsening_statistics;

    /// Changes the mesh in place. Removed points stay in the store until
    /// working_mesh::compact().
    [[nodiscard]] result<coarsen_statistics> coarsen( working_mesh& mesh, const coarsen_options& options );
} // namespace tetramesh::refine
