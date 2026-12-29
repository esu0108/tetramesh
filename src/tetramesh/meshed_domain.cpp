#include "tetramesh/meshed_domain.hpp"

#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/error_stage.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/support/stopwatch.hpp"

#include <string>
#include <utility>

namespace tetramesh::detail
{
    result<refine::refine_statistics> refine_domain( meshed_domain& domain, const refinement_options& options,
                                                     const sizing::size_evaluator& size, unsigned threads,
                                                     const support::progress_scope& progress )
    {
        refine::refine_options ro = refiner_options( options, &size, threads );
        ro.triangle_facets = domain.surface.triangle_facets();
        ro.segments = domain.surface.input().segments;
        ro.progress = progress;
        auto r = refine::refine( domain.mesh, domain.surface.triangles(), ro );
        if ( !r ) return with_stage( r.error(), failure_stage::output_validation );
        return r;
    }

    improvement_options make_improvement_options( const std::optional<optimization_options>& optimization,
                                                  bool repair_rounding, double max_radius_edge_ratio,
                                                  const editing::target_measure& target, unsigned threads )
    {
        improvement_options out;
        if ( optimization )
            out.optimization = optimizer_options( *optimization, max_radius_edge_ratio, target, threads );
        if ( repair_rounding ) out.repair = repair_options( optimization, max_radius_edge_ratio, target, threads );
        return out;
    }

    namespace
    {
        void store( optimization_statistics& to, const optimize::optimize_statistics& from )
        {
            to.passes = from.passes;
            to.face_removals = from.face_removals;
            to.edge_removals = from.edge_removals;
            to.smoothed = from.smoothed;
            to.boundary_smoothed = from.boundary_smoothed;
            to.insertions = from.insertions;
            to.parallel_rounds = from.parallel_rounds;
            to.round_changes = from.round_changes;
            to.min_dihedral_before = from.min_dihedral_before;
            to.min_dihedral_after = from.min_dihedral_after;
        }

        [[nodiscard]] result<void> improve( editing::constrained_mesh& mesh, improvement_options options,
                                            const support::progress_scope& progress, generate_statistics& statistics )
        {
            // The usual share of the time.
            const double optimization_share = options.optimization ? 0.95 : 0.0;
            support::stopwatch watch;
            if ( options.optimization )
            {
                options.optimization->progress = progress.part( 0, optimization_share );
                const auto r = optimize::optimize( mesh, *options.optimization );
                if ( !r ) return std::unexpected( r.error() );
                store( statistics.optimization, *r );
                watch.lap( statistics.timings.optimization );
            }
            if ( options.repair )
            {
                options.repair->progress = progress.part( optimization_share, 1 );
                const auto r = optimize::optimize( mesh, *options.repair );
                if ( !r ) return std::unexpected( r.error() );
                statistics.rounding.inverted_before_repair = r->inverted_before;
                statistics.rounding.repair_points = r->repair_insertions;
                watch.lap( statistics.timings.rounding_repair );
            }
            return {};
        }

        // Frees the domain.
        [[nodiscard]] result<tet_mesh> build_output( meshed_domain domain, unsigned threads,
                                                     generate_statistics& statistics )
        {
            // Finds errors early. That no tetrahedra overlap is confirmed by check_output().
            const auto check =
                delaunay::check_triangulation( domain.mesh.tr(), delaunay::check_level::neighbors, threads );
            if ( !check.ok )
                return std::unexpected(
                    error{ error_code::internal_error, "tetrahedralization invalid: " + check.message } );
            return build_tet_mesh( domain.mesh, std::move( domain.surface ), statistics );
        }
    } // namespace

    result<generate_result> finish( meshed_domain domain, const improvement_options& improvement, unsigned threads,
                                    const char* who, support::run_monitor& monitor, generate_statistics statistics )
    {
        constexpr failure_stage stage = failure_stage::output_validation;
        if ( auto r = improve( domain.mesh, improvement, monitor.begin( progress_stage::optimization ), statistics );
             !r )
            return with_stage( r.error(), stage );
        monitor.begin( progress_stage::output );
        support::stopwatch watch;
        const surface_mesh_view input = domain.surface.input();
        const bool may_leave_out_input = domain.may_leave_out_input;
        auto mesh = build_output( std::move( domain ), threads, statistics );
        if ( !mesh )
        {
            error e = mesh.error();
            e.message = std::string( who ) + ": " + e.message;
            return with_stage( std::move( e ), stage );
        }
        watch.lap( statistics.timings.output );
        monitor.check();
        if ( auto r = check_output( *mesh, input, threads, may_leave_out_input, who ); !r )
            return std::unexpected( r.error() );
        watch.lap( statistics.timings.output_validation );
        return generate_result{ std::move( *mesh ), std::move( statistics ) };
    }
} // namespace tetramesh::detail
