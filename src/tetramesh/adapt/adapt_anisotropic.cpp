#include "tetramesh/adapt/remesh.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/adapt/coarsener.hpp"
#include "tetramesh/editing/metric.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/adapt/splitter.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/support/guard.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/metric.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh
{
    using remesh::domain_state;
    using remesh::tet_locator;

    namespace
    {
        constexpr const char* who = "adapt_anisotropic";

        [[nodiscard]] result<void> check_options( const anisotropic_options& options, std::size_t tetrahedra )
        {
            if ( static_cast<bool>( options.metric.function ) == !options.element_metrics.empty() )
                return remesh::invalid( who, "exactly one of metric.function and element_metrics must be given" );
            if ( !options.element_metrics.empty() && options.element_metrics.size() != tetrahedra )
                return remesh::invalid( who, "element_metrics must have one entry per tetrahedron" );
            for ( const metric_tensor& m : options.element_metrics )
                if ( !is_metric( m ) )
                    return remesh::invalid( who, "element_metrics must be symmetric positive definite" );
            if ( !( options.min_length > 0 && options.min_length < options.max_length &&
                    std::isfinite( options.max_length ) ) )
                return remesh::invalid( who, "lengths must satisfy 0 < min_length < max_length < infinity" );
            if ( !( options.max_radius_edge_ratio >= 0 ) )
                return remesh::invalid( who, "max_radius_edge_ratio must not be negative" );
            if ( !detail::is_dihedral_target( options.min_dihedral_deg ) )
                return remesh::invalid( who, "min_dihedral_deg must be in [0, 90]" );
            if ( !detail::is_dihedral_target( options.optimization.min_dihedral_deg ) )
                return remesh::invalid( who, "optimization.min_dihedral_deg must be in [0, 90]" );
            return {};
        }

        metric_field target_field( const anisotropic_options& options, const std::shared_ptr<tet_locator>& locator )
        {
            metric_field field = options.metric;
            if ( options.element_metrics.empty() ) return field;
            const std::vector<metric_tensor> metrics( options.element_metrics.begin(), options.element_metrics.end() );
            field.function = [ locator, metrics ]( const std::array<double, 3>& p )
            {
                const index_t t = locator->locate( p );
                return t == invalid_index ? metrics.front() : metrics[ t ];
            };
            return field;
        }

        [[nodiscard]] result<void> check_metric( const metric_field& field, const tet_mesh& mesh )
        {
            for ( std::size_t v = 0; v < mesh.coordinates.size() / 3; ++v )
                if ( !is_metric( field.function( geometry::point_at( mesh.coordinates, v ) ) ) )
                    return remesh::invalid( who, "the metric is not symmetric positive definite at vertex " +
                                                     std::to_string( v ) );
            return {};
        }

        // Estimated from the volume of the mesh in the metric.
        std::size_t default_point_limit( const metric_field& field, const tet_mesh& mesh, std::size_t points )
        {
            double unit_tetrahedra = 0;
            for ( std::size_t t = 0; t < mesh.tetrahedra.size() / 4; ++t )
            {
                std::array<editing::vec, 4> c{};
                for ( std::size_t i = 0; i < 4; ++i )
                    c[ i ] = geometry::point_at( mesh.coordinates, mesh.tetrahedra[ 4 * t + i ] );
                const editing::vec centroid = editing::scale(
                    editing::add( editing::add( editing::add( c[ 0 ], c[ 1 ] ), c[ 2 ] ), c[ 3 ] ), 0.25 );
                editing::metric_factor r{};
                if ( !editing::cholesky( field.function( centroid ), r ) ) continue;
                const double volume = std::fabs( editing::dot( editing::sub( c[ 1 ], c[ 0 ] ),
                                                               editing::cross( editing::sub( c[ 2 ], c[ 0 ] ),
                                                                               editing::sub( c[ 3 ], c[ 0 ] ) ) ) ) /
                                      6.0;
                // Divided by the volume of the regular tetrahedron with edge 1; det R =
                // r00 r11 r22.
                unit_tetrahedra += volume * r[ 0 ] * r[ 3 ] * r[ 5 ] / ( std::sqrt( 2.0 ) / 12.0 );
            }
            // An ideal mesh has about one vertex per 5 to 6 tetrahedra.
            const double limit = 4.0 * unit_tetrahedra / 5.0 + static_cast<double>( points ) + 10000.0;
            return static_cast<std::size_t>( std::fmin( limit, 4e9 ) );
        }

        optimize::optimize_options metric_optimizer( const anisotropic_options& options,
                                                     const editing::metric_ref& metric, std::size_t passes )
        {
            optimization_options o = options.optimization;
            o.max_passes = passes;
            o.insertion = false; // a Delaunay cavity would undo the shapes
            return detail::optimizer_options( o, options.max_radius_edge_ratio,
                                              editing::target_measure( metric, options.max_length ), options.threads );
        }

        struct adaptation
        {
            anisotropy_statistics splits;
            coarsening_statistics contractions;
        };

        [[nodiscard]] result<adaptation> adapt( editing::working_mesh mesh, remesh::split_options so,
                                                const anisotropic_options& options, const editing::metric_ref& metric,
                                                const support::progress_scope& progress )
        {
            so.target = editing::target_measure( metric, 1.0 );
            so.max_length = options.max_length;
            remesh::coarsen_options co;
            co.target = editing::target_measure( metric, options.max_length );
            co.min_edge_ratio = options.min_length;
            co.max_radius_edge_ratio = options.max_radius_edge_ratio;
            co.min_dihedral_deg = options.min_dihedral_deg;
            co.max_passes = 1;
            co.threads = options.threads;
            optimize::optimize_options oo = metric_optimizer( options, metric, 1 );
            adaptation done;
            for ( std::size_t pass = 0; pass < options.max_passes; ++pass )
            {
                ++done.splits.passes;
                const support::progress_scope own = progress.pass( pass );
                // The usual shares of the time.
                so.progress = own.part( 0, 0.3 );
                co.progress = own.part( 0.3, 0.6 );
                oo.progress = own.part( 0.6, 1 );
                const auto splits = remesh::split_long_edges( mesh, so, done.splits );
                if ( !splits ) return std::unexpected( splits.error() );
                co.first_pass = pass;
                const auto c = remesh::coarsen( mesh, co );
                if ( !c ) return std::unexpected( c.error() );
                remesh::add( done.contractions, *c );
                if ( options.optimization.enabled )
                    if ( auto r = optimize::optimize( mesh, oo ); !r ) return std::unexpected( r.error() );
                // Later rounds change little.
                const std::size_t changes = *splits + c->removed_interior + c->removed_facet + c->removed_segment;
                if ( done.splits.point_limit || changes * 200 < mesh.tr.store().size() ) break;
            }
            return done;
        }

        [[nodiscard]] result<adapt_anisotropic_result> adapt_anisotropic_unguarded( const tet_mesh& mesh,
                                                                                    const surface_mesh_view& input,
                                                                                    const anisotropic_options& options )
        {
            if ( auto r = check_options( options, mesh.tetrahedra.size() / 4 ); !r )
                return std::unexpected( r.error() );
            support::run_monitor monitor(
                options.on_progress, remesh::stages( progress_stage::anisotropic_adaptation, options.optimization ) );
            monitor.begin( progress_stage::input_validation );
            result<domain_state> ds = remesh::rebuild( mesh, input, options.threads, who );
            if ( !ds ) return std::unexpected( ds.error() );
            const auto locator = std::make_shared<tet_locator>( mesh.coordinates, mesh.tetrahedra );
            const metric_field field = target_field( options, locator );
            if ( auto r = check_metric( field, mesh ); !r ) return std::unexpected( r.error() );
            const editing::metric_ref metric( field );

            remesh::split_options so;
            so.max_points = options.max_points != 0 ? options.max_points
                                                    : default_point_limit( field, mesh, ds->tr->store().size() );
            so.triangles = ds->triangles;
            so.triangle_facets = ds->triangle_facets;
            const auto adapted =
                adapt( ds->mesh(), so, options, metric, monitor.begin( progress_stage::anisotropic_adaptation ) );
            if ( !adapted ) return std::unexpected( adapted.error() );
            detail::improvement_options improvement;
            if ( options.optimization.enabled )
                improvement.optimization = metric_optimizer( options, metric, options.optimization.max_passes );
            // The Euclidean limits do not apply to this mesh.
            if ( options.repair_rounding )
                improvement.repair =
                    detail::repair_options( options.optimization, 0, editing::target_measure(), options.threads );
            const auto improved =
                detail::improve( ds->mesh(), improvement, monitor.begin( progress_stage::optimization ) );
            if ( !improved ) return std::unexpected( improved.error() );

            ds->mesh().compact();
            monitor.begin( progress_stage::output );
            auto done = remesh::finish( *ds, mesh, input, *locator, options.threads, who, *improved );
            if ( !done ) return std::unexpected( done.error() );
            adapt_anisotropic_result out{ std::move( done->mesh ), std::move( done->parent_tetrahedra ), {} };
            detail::take_statistics( out.statistics, done->statistics );
            out.statistics.coarsening = adapted->contractions;
            out.statistics.anisotropy = adapted->splits;
            return out;
        }
    } // namespace

    result<adapt_anisotropic_result> adapt_anisotropic( const tet_mesh& mesh, const surface_mesh_view& input,
                                                        const anisotropic_options& options )
    {
        return support::guard( who,
                               [ & ]
                               {
                                   return adapt_anisotropic_unguarded( mesh, input, options );
                               } );
    }
} // namespace tetramesh
