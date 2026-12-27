#pragma once
// Makes the segments of the input edges of the triangulation, by flips if possible
// (constrained_triangulation.hpp). The others are split by points that lie exactly on them.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <span>
#include <vector>

namespace tetramesh::constrained
{
    struct segment
    {
        index_t a;
        index_t b;
    };

    /// The vertices from a (t = 0) to b (t = 1).
    struct segment_chain
    {
        segment seg;
        std::vector<index_t> vertices;
        std::vector<double> params;
    };

    struct segment_recovery_options
    {
        /// 0: 32 * segments + 1024
        std::size_t max_steiner_points = 0;
        unsigned threads = 0; ///< 0: all hardware threads
        support::progress_scope progress;
    };

    struct segment_recovery_statistics
    {
        std::size_t segments = 0;
        std::size_t initially_missing = 0;
        std::size_t steiner_points = 0;
    };

    struct segment_recovery_result
    {
        std::vector<segment_chain> chains; ///< in the order of the input
        segment_recovery_statistics statistics;
    };

    /// Each once, with a < b, sorted.
    [[nodiscard]] std::vector<segment> segments_of_triangles( std::span<const index_t> triangles );

    /// The triangulation must be Delaunay.
    /// Errors: invalid_input (a segment without two different vertices),
    /// boundary_recovery_failure.
    [[nodiscard]] result<segment_recovery_result> recover_segments( delaunay::triangulation& tr,
                                                                    std::span<const segment> segments,
                                                                    const segment_recovery_options& options = {} );

    /// Every piece is an edge of `tr`.
    [[nodiscard]] bool chain_is_recovered( const delaunay::triangulation& tr, const segment_chain& chain );
} // namespace tetramesh::constrained
