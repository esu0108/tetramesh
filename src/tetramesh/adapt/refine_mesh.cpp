#include "tetramesh/adapt/remesh.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/option_checks.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/support/guard.hpp"

#include <tetramesh/adapt.hpp>

#include <cstddef>
#include <memory>
#include <utility>

namespace tetramesh
{
    using remesh::domain_state;
    using remesh::tet_locator;

    namespace
    {
        constexpr const char* who = "refine_mesh";

        [[nodiscard]] result<void> check_options( const adapt_options& options, std::size_t tetrahedra )
        {
            if ( auto r = detail::check_refinement( who, options.refinement ); !r ) return r;
            if ( auto r = detail::check_optimization( who, options.optimization ); !r ) return r;
            return detail::check_per_tetrahedron( who, "element_sizes", options.element_sizes.size(), tetrahedra );
        }

        [[nodiscard]] result<refine_mesh_result>
        refine_mesh_unguarded( const tet_mesh& mesh, const surface_mesh_view& input, const adapt_options& options )
        {
            if ( auto r = check_options( options, mesh.tetrahedra.size() / 4 ); !r )
                return std::unexpected( r.error() );
            support::run_monitor monitor( options.on_progress,
                                          remesh::stages( progress_stage::refinement, options.optimization ) );
            monitor.begin( progress_stage::input_validation );
            result<domain_state> ds = remesh::rebuild( mesh, input, options.threads, who );
            if ( !ds ) return std::unexpected( ds.error() );
            const auto locator = std::make_shared<tet_locator>( mesh.coordinates, mesh.tetrahedra );
            const size_field field =
                remesh::with_element_sizes( options.refinement.size, options.element_sizes, locator );
            const sizing::size_evaluator size( field, ds->mesh().region_borders() );

            refine::refine_options ro = detail::refiner_options( options.refinement, &size, options.threads );
            ro.triangle_facets = ds->triangle_facets;
            ro.segments = ds->segment_list;
            ro.given_points = ds->tr->store().size();
            ro.progress = monitor.begin( progress_stage::refinement );
            editing::working_mesh working = ds->mesh();
            auto refined = refine::refine( working, ds->triangles, ro );
            if ( !refined )
            {
                error e = refined.error();
                e.stage = failure_stage::output_validation;
                return std::unexpected( std::move( e ) );
            }
            const double max_ratio = options.refinement.max_radius_edge_ratio;
            const auto improved = detail::improve(
                working,
                detail::make_improvement_options( options.optimization, options.repair_rounding, max_ratio,
                                                  editing::target_measure( &size ), options.threads ),
                monitor.begin( progress_stage::optimization ) );
            if ( !improved ) return std::unexpected( improved.error() );

            monitor.begin( progress_stage::output );
            auto done = remesh::finish( *ds, mesh, input, *locator, options.threads, who, *improved );
            if ( !done ) return std::unexpected( done.error() );
            refine_mesh_result out{ std::move( done->mesh ), std::move( done->parent_tetrahedra ), {} };
            detail::take_statistics( out.statistics, done->statistics );
            detail::store_refinement_results( out.statistics.refinement, out.mesh.diagnostics, *refined );
            return out;
        }
    } // namespace

    result<refine_mesh_result> refine_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                            const adapt_options& options )
    {
        return support::guard( who,
                               [ & ]
                               {
                                   return refine_mesh_unguarded( mesh, input, options );
                               } );
    }
} // namespace tetramesh
