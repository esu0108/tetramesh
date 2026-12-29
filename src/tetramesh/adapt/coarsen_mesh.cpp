#include "tetramesh/adapt/remesh.hpp"
#include "tetramesh/adapt/coarsener.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/option_checks.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/support/guard.hpp"

#include <tetramesh/adapt.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <utility>

namespace tetramesh
{
    using remesh::tet_locator;

    namespace
    {
        constexpr const char* who = "coarsen_mesh";

        [[nodiscard]] result<void> check_options( const coarsen_options& options, std::size_t tetrahedra )
        {
            if ( !( options.min_edge_ratio > 0 && options.min_edge_ratio < 1 ) )
                return detail::invalid_input( who, "min_edge_ratio must be in (0, 1)" );
            if ( auto r = detail::check_size( who, options.size ); !r ) return r;
            if ( auto r = detail::check_shape_limits( who, options.max_radius_edge_ratio, options.min_dihedral_deg );
                 !r )
                return r;
            if ( auto r = detail::check_optimization( who, options.optimization ); !r ) return r;
            return detail::check_per_tetrahedron( who, "element_sizes", options.element_sizes.size(), tetrahedra );
        }

        [[nodiscard]] result<coarsening_statistics> contract( editing::constrained_mesh& mesh,
                                                              const coarsen_options& options,
                                                              const editing::target_measure& target,
                                                              const support::progress_scope& progress )
        {
            remesh::coarsen_options co;
            co.target = target;
            co.min_edge_ratio = options.min_edge_ratio;
            co.max_radius_edge_ratio = options.max_radius_edge_ratio;
            co.min_dihedral_deg = options.min_dihedral_deg;
            co.max_passes = 1;
            co.threads = options.threads;
            // After each pass.
            std::optional<optimize::optimize_options> optimization;
            if ( options.optimization )
            {
                optimization = detail::optimizer_options( *options.optimization, options.max_radius_edge_ratio, target,
                                                          options.threads );
                optimization->max_passes = 1;
            }
            coarsening_statistics total;
            for ( std::size_t pass = 0; pass < options.max_passes; ++pass )
            {
                co.first_pass = pass;
                // The usual shares of the time.
                co.progress = progress.pass( pass ).part( 0, 0.6 );
                const auto s = remesh::coarsen( mesh, co );
                if ( !s ) return std::unexpected( s.error() );
                remesh::add( total, *s );
                if ( s->removed_interior + s->removed_facet + s->removed_segment == 0 ) break;
                if ( !optimization ) continue;
                optimization->progress = progress.pass( pass ).part( 0.6, 1 );
                if ( auto r = optimize::optimize( mesh, *optimization ); !r ) return std::unexpected( r.error() );
            }
            mesh.compact();
            return total;
        }

        [[nodiscard]] result<coarsen_mesh_result>
        coarsen_mesh_unguarded( const tet_mesh& mesh, const surface_mesh_view& input, const coarsen_options& options )
        {
            if ( auto r = check_options( options, mesh.tetrahedra.size() / 4 ); !r )
                return std::unexpected( r.error() );
            support::run_monitor monitor(
                options.on_progress, remesh::stages( progress_stage::coarsening, options.optimization.has_value() ) );
            monitor.begin( progress_stage::input_validation );
            auto domain = remesh::rebuild( mesh, input, options.threads, who );
            if ( !domain ) return std::unexpected( domain.error() );
            const auto locator = std::make_shared<tet_locator>( mesh.coordinates, mesh.tetrahedra );
            const size_field field = remesh::with_element_sizes( options.size, options.element_sizes, locator );
            const sizing::size_evaluator size( field, domain->mesh.region_borders() );
            const editing::target_measure target( &size );

            const auto coarsened =
                contract( domain->mesh, options, target, monitor.begin( progress_stage::coarsening ) );
            if ( !coarsened ) return std::unexpected( coarsened.error() );
            auto out = remesh::finish<coarsen_mesh_statistics>(
                std::move( *domain ), *locator,
                detail::make_improvement_options( options.optimization, options.repair_rounding,
                                                  options.max_radius_edge_ratio, target, options.threads ),
                options.threads, who, monitor );
            if ( out ) out->statistics.coarsening = *coarsened;
            return out;
        }
    } // namespace

    result<coarsen_mesh_result> coarsen_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                              const coarsen_options& options )
    {
        return support::guard( who,
                               [ & ]
                               {
                                   return coarsen_mesh_unguarded( mesh, input, options );
                               } );
    }
} // namespace tetramesh
