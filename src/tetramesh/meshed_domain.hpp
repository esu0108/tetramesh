#pragma once
// The steps that generate() and the functions of adapt.hpp share.

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/editing/measure.hpp"
#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>

#include <optional>

namespace tetramesh::detail
{
    /// A mesh and the input that it follows.
    struct meshed_domain
    {
        editing::constrained_mesh mesh;
        meshed_surface surface;
        bool may_leave_out_input = false; ///< whether parts of the input may lie outside the mesh
    };

    [[nodiscard]] result<refine::refine_statistics> refine_domain( meshed_domain& domain,
                                                                   const refinement_options& options,
                                                                   const sizing::size_evaluator& size, unsigned threads,
                                                                   const support::progress_scope& progress );

    /// Steps without options are left out.
    struct improvement_options
    {
        std::optional<optimize::optimize_options> optimization;
        std::optional<optimize::optimize_options> repair; ///< of tetrahedra inverted by rounding
    };

    /// Keeps max_radius_edge_ratio (0: none) and the lengths of `target`.
    [[nodiscard]] improvement_options make_improvement_options( const std::optional<optimization_options>& optimization,
                                                                bool repair_rounding, double max_radius_edge_ratio,
                                                                const editing::target_measure& target,
                                                                unsigned threads );

    /// Improves the mesh, then builds and checks the output. Adds the statistics and timings of
    /// these steps to `statistics`. `who` starts the error messages.
    [[nodiscard]] result<generate_result> finish( meshed_domain domain, const improvement_options& improvement,
                                                  unsigned threads, const char* who, support::run_monitor& monitor,
                                                  generate_statistics statistics = {} );
} // namespace tetramesh::detail
