#pragma once
// Changes to a generated mesh: refinement, coarsening, anisotropic adaptation.

#include <tetramesh/generate.hpp>
#include <tetramesh/metric.hpp>
#include <tetramesh/progress.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh
{
    struct adapt_options
    {
        /// Targets as in generate(). `enabled` is ignored: refinement always runs.
        refinement_options refinement;
        /// Target size per tetrahedron of the given mesh, used together with
        /// refinement.size (the smaller applies). Empty: none. A non-positive, infinite
        /// or NaN entry means no target there.
        std::span<const double> element_sizes;
        /// As in generate(). Off by default: it changes tetrahedra anywhere in the mesh,
        /// not only where it was refined.
        optimization_options optimization;
        bool repair_rounding = true;
        /// CPU threads (0: all hardware threads). The result does not depend on it.
        unsigned threads = 0;
        /// Reports the progress, and can stop the run.
        progress_callback on_progress;
    };

    struct coarsen_options
    {
        /// Target size h: edges shorter than min_edge_ratio * h are contracted, where
        /// that leaves no edge longer than h. At least one of size and element_sizes must
        /// give a size.
        size_field size;
        /// As in adapt_options.
        std::span<const double> element_sizes;
        double min_edge_ratio = 0.5;
        /// A contraction may not leave a tetrahedron with a larger radius-edge ratio (0:
        /// no limit) or a smaller dihedral angle, unless the tetrahedra it replaces were
        /// as bad.
        double max_radius_edge_ratio = 2.0;
        double min_dihedral_deg = 5.0;
        /// Each pass over the short edges is followed by one pass of the optimization, if
        /// enabled.
        std::size_t max_passes = 8;
        optimization_options optimization = default_optimization();
        bool repair_rounding = true;
        /// CPU threads (0: all hardware threads). The result does not depend on it.
        unsigned threads = 0;
        /// Reports the progress, and can stop the run.
        progress_callback on_progress;

        static optimization_options default_optimization()
        {
            optimization_options o;
            o.enabled = true;
            return o;
        }
    };

    struct anisotropic_options
    {
        /// The target metric. Exactly one of metric.function and element_metrics must be
        /// given.
        metric_field metric;
        /// One metric per tetrahedron of the given mesh.
        std::span<const metric_tensor> element_metrics;
        /// Lengths in the metric: longer edges are split, shorter ones contracted where
        /// that leaves no edge above max_length.
        double max_length = 1.4142135623730951;
        double min_length = 0.70710678118654752;
        /// Limits in the metric, as in coarsen_options.
        double max_radius_edge_ratio = 2.0;
        double min_dihedral_deg = 5.0;
        /// Stops earlier once a round changes little.
        std::size_t max_passes = 10;
        /// Upper bound on the number of vertices; 0: estimated from the metric. If it is
        /// reached, statistics.anisotropy.point_limit is set.
        std::size_t max_points = 0;
        /// Measured in the metric; `insertion` is not used.
        optimization_options optimization = default_optimization();
        bool repair_rounding = true;
        /// CPU threads (0: all hardware threads). The result does not depend on it.
        unsigned threads = 0;
        /// Reports the progress, and can stop the run.
        progress_callback on_progress;

        static optimization_options default_optimization()
        {
            optimization_options o;
            o.enabled = true;
            return o;
        }
    };

    struct refine_mesh_statistics
    {
        std::size_t steiner_points = 0;
        std::size_t tetrahedra = 0;
        std::size_t regions = 0;
        refinement_statistics refinement;
        optimization_statistics optimization;
        rounding_statistics rounding;
    };

    struct coarsen_mesh_statistics
    {
        std::size_t steiner_points = 0;
        std::size_t tetrahedra = 0;
        std::size_t regions = 0;
        coarsening_statistics coarsening;
        optimization_statistics optimization;
        rounding_statistics rounding;
    };

    struct adapt_anisotropic_statistics
    {
        std::size_t steiner_points = 0;
        std::size_t tetrahedra = 0;
        std::size_t regions = 0;
        anisotropy_statistics anisotropy;
        coarsening_statistics coarsening;
        optimization_statistics optimization;
        rounding_statistics rounding;
    };

    /// parent_tetrahedra: for each new tetrahedron, the one of the given mesh containing
    /// its centroid.
    template <typename Statistics>
    struct adapt_result
    {
        tet_mesh mesh;
        std::vector<index_t> parent_tetrahedra;
        Statistics statistics;
    };

    using refine_mesh_result = adapt_result<refine_mesh_statistics>;
    using coarsen_mesh_result = adapt_result<coarsen_mesh_statistics>;
    using adapt_anisotropic_result = adapt_result<adapt_anisotropic_statistics>;

    /// Adapts a mesh made by generate() from `input` to an anisotropic metric by splitting
    /// and contracting edges, flips and smoothing. The boundary, the regions and the input
    /// points are kept.
    /// Errors: as refine_mesh(), and invalid_input for an invalid metric.
    [[nodiscard]] result<adapt_anisotropic_result>
    adapt_anisotropic( const tet_mesh& mesh, const surface_mesh_view& input, const anisotropic_options& options );

    /// Coarsens a mesh made by generate() from `input` by contracting short edges. The
    /// boundary, the regions and the input points are kept.
    /// Errors: as refine_mesh().
    [[nodiscard]] result<coarsen_mesh_result> coarsen_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                                            const coarsen_options& options );

    /// Refines a mesh made by generate() from `input` where it does not meet the targets.
    /// The boundary, the regions and the existing points are kept.
    /// Errors: invalid_input (options, or a mesh that does not match `input`),
    /// unsupported_geometry (capacity), out_of_memory, cancelled, internal_error.
    [[nodiscard]] result<refine_mesh_result> refine_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                                          const adapt_options& options );
} // namespace tetramesh
