#pragma once
// Segment recovery after Si & Gaertner 2005 (doi:10.1007/3-540-29090-7_9): missing
// segments are split by points that lie exactly on them until every piece is an edge of
// the Delaunay tetrahedralization. A piece is split at a distance given by its reference
// point: the vertex in its diametral ball with the largest circumradius with it. Not in the
// paper: the distance is measured from the end where other segments are closer, and is
// rounded where the reference point is not at a distance from the same end.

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
        std::size_t passes = 0;
        std::size_t max_subsegments_per_segment = 1;
    };

    struct segment_recovery_result
    {
        std::vector<segment_chain> chains; ///< in the order of the input
        segment_recovery_statistics statistics;
    };

    /// Each once, with a < b, sorted.
    [[nodiscard]] std::vector<segment> segments_of_triangles( std::span<const index_t> triangles );

    /// Errors: boundary_recovery_failure (too many points), numerical_failure (a piece
    /// too short to split).
    [[nodiscard]] result<segment_recovery_result> recover_segments( delaunay::triangulation& tr,
                                                                    std::span<const segment> segments,
                                                                    const segment_recovery_options& options = {} );

    /// Every piece is an edge of `tr`.
    [[nodiscard]] bool chain_is_recovered( const delaunay::triangulation& tr, const segment_chain& chain );
} // namespace tetramesh::constrained
