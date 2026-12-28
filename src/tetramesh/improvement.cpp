#include "tetramesh/improvement.hpp"

#include "tetramesh/internal_options.hpp"
#include "tetramesh/support/stopwatch.hpp"

namespace tetramesh::detail
{
    improvement_options make_improvement_options( const optimization_options& optimization, bool repair_rounding,
                                                  double max_radius_edge_ratio, const editing::target_measure& target,
                                                  unsigned threads )
    {
        improvement_options out;
        if ( optimization.enabled )
            out.optimization = optimizer_options( optimization, max_radius_edge_ratio, target, threads );
        if ( repair_rounding ) out.repair = repair_options( optimization, max_radius_edge_ratio, target, threads );
        return out;
    }

    result<improvement> improve( editing::constrained_mesh& mesh, improvement_options options,
                                 const support::progress_scope& progress )
    {
        // The usual share of the time.
        const double optimization_share = options.optimization ? 0.95 : 0.0;
        support::stopwatch watch;
        improvement out;
        if ( options.optimization )
        {
            options.optimization->progress = progress.part( 0, optimization_share );
            const auto r = optimize::optimize( mesh, *options.optimization );
            if ( !r ) return std::unexpected( r.error() );
            out.optimization = *r;
            watch.lap( out.optimization_seconds );
        }
        if ( options.repair )
        {
            options.repair->progress = progress.part( optimization_share, 1 );
            const auto r = optimize::optimize( mesh, *options.repair );
            if ( !r ) return std::unexpected( r.error() );
            out.inverted_before_repair = r->inverted_before;
            out.repair_points = r->repair_insertions;
            watch.lap( out.repair_seconds );
        }
        return out;
    }
} // namespace tetramesh::detail
