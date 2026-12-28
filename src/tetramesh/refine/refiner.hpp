#pragma once
// Constrained Delaunay refinement (Shewchuk 1998). In this order, it splits
// 1. subsegments with a vertex in their diametral ball,
// 2. subfacets with a vertex in their smallest circumscribed ball,
// 3. tetrahedra above the radius-edge bound or the size, at their circumcenter, or the
// constraint that keeps the circumcenter out.
// It need not end near small input angles; a budget of points bounds it.

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    struct refine_options
    {
        double max_radius_edge_ratio = 2.0;           ///< 0: no limit
        const sizing::size_evaluator* size = nullptr; ///< nullptr: no size
        std::size_t max_points = 0;                   ///< 0: estimated
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 1;
        rounds::region_options regions{ .min_work = 512, .min_vertices = 4096 };
        std::size_t max_rounds = 4; ///< per batch
        /// Candidates with a circumradius above this times the median go first, one at a
        /// time (0: none), unless their center is outside the box around the input.
        double large_candidate_ratio = 4.0;
        /// No split for the shape makes an edge shorter than this times the local feature
        /// size (0: off).
        double feature_size_factor = 0.125;
        /// Facet of each input triangle, named by one of its triangles (empty: each its
        /// own). The edges inside a facet are no constraints.
        std::span<const index_t> triangle_facets{};
        /// The constraint segments given with the input (vertex pairs).
        std::span<const index_t> segments{};
        /// Interior points with a smaller id do not encroach on constraints.
        std::size_t given_points = 0;
        support::progress_scope progress;
    };

    struct refine_statistics
    {
        std::size_t segment_points = 0;
        std::size_t facet_points = 0;
        std::size_t interior_points = 0;
        std::size_t rejected = 0;     ///< refused by the exact checks
        std::size_t unsplittable = 0; ///< too short to split
        std::size_t flips = 0;
        bool budget_exhausted = false;
        std::size_t point_budget = 0; ///< the bound that applied
        /// Per vertex; empty without the local floor. An upper bound at the interior points.
        std::vector<double> feature_size;
        double feature_floor = 0;
        std::size_t protected_vertices = 0;         ///< input vertices with an acute corner
        std::size_t protected_skips = 0;            ///< bad tetrahedra left near small angles
        std::size_t protected_insertions = 0;       ///< points added there
        std::size_t size_after_protection_pass = 0; ///< tetrahedra above the size after the last pass
        std::size_t longest_edge_splits = 0;
        std::vector<index_t> protected_vertex_ids;
        std::vector<double> protected_radii;
        std::size_t protected_segments = 0;          ///< input edges with a region around them
        std::vector<index_t> protected_segment_ids;  ///< 2 vertex ids each
        std::vector<double> protected_segment_radii; ///< radius of each
        std::size_t parallel_rounds = 0;
        std::size_t round_insertions = 0;      ///< points added in them
        std::size_t round_boundary_points = 0; ///< of them on constraints
        std::size_t round_deferred = 0;        ///< candidates left to the sequential loop
    };

    /// Changes the mesh in place. `triangles`: the input triangles.
    [[nodiscard]] result<refine_statistics> refine( constrained_mesh& mesh, std::span<const index_t> triangles,
                                                    const refine_options& options );
} // namespace tetramesh::refine
