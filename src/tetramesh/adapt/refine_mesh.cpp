#include "tetramesh/adapt/remesh.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/option_checks.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/support/guard.hpp"

#include <tetramesh/adapt.hpp>

#include <cstddef>
#include <memory>
#include <utility>

namespace tetramesh
{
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
            auto domain = remesh::rebuild( mesh, input, options.threads, who );
            if ( !domain ) return std::unexpected( domain.error() );
            const auto locator = std::make_shared<tet_locator>( mesh.coordinates, mesh.tetrahedra );
            const size_field field =
                remesh::with_element_sizes( options.refinement.size, options.element_sizes, locator );
            const sizing::size_evaluator size( field, domain->mesh.region_borders() );

            auto refined = detail::refine_domain( *domain, options.refinement, size, options.threads,
                                                  monitor.begin( progress_stage::refinement ) );
            if ( !refined ) return std::unexpected( refined.error() );
            auto out = remesh::finish<refine_mesh_statistics>(
                std::move( *domain ), *locator,
                detail::make_improvement_options( options.optimization, options.repair_rounding,
                                                  options.refinement.max_radius_edge_ratio,
                                                  editing::target_measure( &size ), options.threads ),
                options.threads, who, monitor );
            if ( !out ) return out;
            detail::store_refinement_results( out->statistics.refinement, out->mesh.diagnostics, *refined );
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
