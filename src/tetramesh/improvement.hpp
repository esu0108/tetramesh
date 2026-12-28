#pragma once
// The last changes to a mesh before the output: optimization, then the repair of
// tetrahedra inverted by rounding.

#include <tetramesh/generate.hpp>

#include "tetramesh/editing/measure.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>
#include <optional>

namespace tetramesh::detail
{
    /// Steps without options are left out.
    struct improvement_options
    {
        std::optional<optimize::optimize_options> optimization;
        std::optional<optimize::optimize_options> repair;
    };

    /// Keeps max_radius_edge_ratio (0: none) and the lengths of `target`.
    [[nodiscard]] improvement_options make_improvement_options( const optimization_options& optimization,
                                                                bool repair_rounding, double max_radius_edge_ratio,
                                                                const editing::target_measure& target,
                                                                unsigned threads );

    struct improvement
    {
        optimize::optimize_statistics optimization;
        std::size_t inverted_before_repair = 0;
        std::size_t repair_points = 0;
        double optimization_seconds = 0;
        double repair_seconds = 0;
    };

    [[nodiscard]] result<improvement> improve( editing::constrained_mesh& mesh, improvement_options options,
                                               const support::progress_scope& progress );
} // namespace tetramesh::detail
