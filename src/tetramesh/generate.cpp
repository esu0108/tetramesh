#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/error_stage.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/meshed_domain.hpp"
#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/option_checks.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/spaces.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/run_monitor.hpp"
#include "tetramesh/support/stopwatch.hpp"
#include "tetramesh/surface/find_planes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/validation.hpp>

#include <algorithm>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using delaunay::triangulation;
        using detail::with_stage;
        using geometry::point3d;

        std::unexpected<error> invalid_after( const char* what, const std::string& message )
        {
            return std::unexpected(
                error{ error_code::internal_error,
                       std::string( "generate: tetrahedralization invalid after " ) + what + ": " + message,
                       failure_stage::output_validation,
                       {} } );
        }

        std::unexpected<error> input_error( const validation_report& report )
        {
            error e = to_error( report );
            e.stage = failure_stage::input_validation;
            for ( const auto& is : report.issues )
            {
                if ( is.severity == issue_severity::error && e.elements.size() < 1000 )
                    e.elements.push_back( is.elements[ 0 ] );
            }
            return std::unexpected( std::move( e ) );
        }

        editing::edge_map subsegment_edges( const std::vector<constrained::segment_chain>& chains )
        {
            editing::edge_map edges;
            for ( const auto& ch : chains )
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                    edges[ editing::edge_key( ch.vertices[ k ], ch.vertices[ k + 1 ] ) ] = { ch.seg.a, ch.seg.b };
            return edges;
        }

        // Takes the lists out of the result to free them.
        editing::face_map take_faces( constrained::facet_recovery_result& facets )
        {
            editing::face_map faces;
            for ( std::size_t i = 0; i < facets.faces.size(); ++i )
                faces.emplace( facets.faces[ i ], facets.face_facet[ i ] );
            std::vector<support::triple>().swap( facets.faces );
            std::vector<index_t>().swap( facets.face_facet );
            return faces;
        }

        // Those of the steps that run.
        [[nodiscard]] result<void> check_options( const generate_options& options )
        {
            constexpr const char* who = "generate";
            if ( !( options.coplanar_tolerance >= 0 && options.coplanar_tolerance <= 1e-3 ) )
                return detail::invalid_input( who, "coplanar_tolerance must be in [0, 1e-3]" );
            if ( options.refinement )
                if ( auto r = detail::check_refinement( who, *options.refinement ); !r ) return r;
            return detail::check_optimization( who, options.optimization );
        }

        support::run_monitor::stages stages( const generate_options& options )
        {
            return { { progress_stage::input_validation, 0.04 },
                     { progress_stage::tetrahedralization, 0.03 },
                     { progress_stage::boundary_recovery, 0.08 },
                     { progress_stage::refinement, options.refinement ? 0.55 : 0.0 },
                     { progress_stage::optimization, options.optimization ? 0.2 : 0.0 },
                     { progress_stage::output, 0.1 } };
        }

        // What all attempts share.
        struct run_context
        {
            const surface_mesh_view& surface;
            const generate_options& options;
            support::run_monitor monitor;
            support::stopwatch watch{};
            double input_validation = 0; // seconds
            double merge_distance = 0;   // the tolerance as a distance; 0 for exact signs
        };

        [[nodiscard]] result<void> validate_input( run_context& run )
        {
            run.monitor.begin( progress_stage::input_validation );
            if ( auto r = check_options( run.options ); !r ) return r;
            validation_options vo;
            vo.plc = run.options.plc;
            vo.threads = run.options.threads;
            const auto report = validate_surface( run.surface, vo );
            if ( !report ) return with_stage( report.error(), failure_stage::input_validation );
            if ( !report->is_valid() ) return input_error( *report );
            run.watch.lap( run.input_validation );
            return {};
        }

        // The stages of generate() after the validation of the input.
        class generation
        {
        public:
            // points: the input vertices.
            generation( run_context& run, const geometry::point_store& points )
                : m_options( run.options ), m_monitor( run.monitor ), m_watch( run.watch ), m_points( points ),
                  m_surface( run.surface, points, run.options.merge_coplanar_facets, run.merge_distance )
            {
                m_statistics.timings.input_validation = run.input_validation;
            }

            [[nodiscard]] result<generate_result> run();

        private:
            [[nodiscard]] result<void> tetrahedralize();
            [[nodiscard]] result<void> recover_boundary();
            // Finds the connected spaces, their nesting and the regions. Leaves only the tetrahedra
            // of the meshed spaces, with their constraints.
            [[nodiscard]] result<detail::meshed_domain> keep_meshed_spaces();
            // The constraint edges outside the meshed spaces. Without seeds, there may be none.
            [[nodiscard]] std::vector<std::uint64_t> unmeshed_edges( std::span<const support::triple> left_out ) const;
            [[nodiscard]] std::unexpected<error> segment_outside( std::uint64_t edge ) const;
            [[nodiscard]] result<generate_result> refine_and_finish( detail::meshed_domain domain );

            // Finds errors of a stage early. That no tetrahedra overlap is confirmed at the end, by
            // validate_mesh().
            [[nodiscard]] result<void> check_structure( const triangulation& tr, delaunay::check_level level,
                                                        const char* after );

            const generate_options& m_options;
            support::run_monitor& m_monitor;
            support::stopwatch& m_watch;

            const geometry::point_store& m_points; // the input vertices
            detail::meshed_surface m_surface;

            // Until the outside is removed.
            std::optional<triangulation> m_tr;
            editing::face_map m_faces;
            editing::edge_map m_edges;

            generate_statistics m_statistics;
        };

        result<void> generation::tetrahedralize()
        {
            delaunay::delaunay_options dopt;
            dopt.threads = m_options.threads;
            dopt.progress = m_monitor.begin( progress_stage::tetrahedralization );
            dopt.planes = m_points.shared_planes();
            const std::vector<point3d> points = geometry::to_points( m_surface.input().coordinates );
            auto built = triangulation::build( points, dopt );
            if ( !built ) return with_stage( built.error(), failure_stage::delaunay );
            m_tr.emplace( std::move( *built ) );
            // Only signs that are not exact can contradict each other.
            return m_points.has_planes()
                       ? check_structure( *m_tr, delaunay::check_level::structure, "the first tetrahedralization" )
                       : result<void>();
        }

        result<void> generation::recover_boundary()
        {
            const support::progress_scope progress = m_monitor.begin( progress_stage::boundary_recovery );
            const std::vector<constrained::segment> list = m_surface.constraint_segments();
            constrained::segment_recovery_options segment_options;
            segment_options.progress = progress.part( 0, 0.5 );
            segment_options.threads = m_options.threads;
            // Signs that contradict each other can ask for more and more points.
            if ( m_points.has_planes() ) segment_options.max_steiner_points = 8 * list.size() + 1024;
            const auto segments = constrained::recover_segments( *m_tr, list, segment_options );
            if ( !segments ) return with_stage( segments.error(), failure_stage::segment_recovery );
            m_watch.lap( m_statistics.timings.segment_recovery );
            constrained::facet_recovery_options facet_options;
            facet_options.progress = progress.part( 0.5, 1 );
            facet_options.threads = m_options.threads;
            auto facets = constrained::recover_facets( *m_tr, m_surface.triangles(), m_surface.triangle_facets(),
                                                       *segments, facet_options );
            if ( !facets ) return with_stage( facets.error(), failure_stage::facet_recovery );
            m_watch.lap( m_statistics.timings.facet_recovery );
            if ( auto r = check_structure( *m_tr, delaunay::check_level::neighbors, "boundary recovery" ); !r )
                return r;

            m_statistics.recovery.missing_segments = segments->statistics.initially_missing;
            m_statistics.recovery.missing_facets = facets->statistics.initially_missing;
            m_statistics.recovery.steiner_points =
                segments->statistics.steiner_points + facets->statistics.steiner_points;
            m_faces = take_faces( *facets );
            m_edges = subsegment_edges( segments->chains );
            return {};
        }

        result<void> generation::check_structure( const triangulation& tr, delaunay::check_level level,
                                                  const char* after )
        {
            m_monitor.check();
            const auto check = delaunay::check_triangulation( tr, level, m_options.threads );
            if ( !check.ok ) return invalid_after( after, check.message );
            return {};
        }

        result<detail::meshed_domain> generation::keep_meshed_spaces()
        {
            m_monitor.check();
            const auto spaces =
                detail::classify_spaces( *m_tr, m_faces, m_options.region_seeds, m_options.plc, m_options.threads );
            if ( !spaces ) return std::unexpected( spaces.error() );
            for ( std::uint32_t c = detail::outside_component + 1; c < spaces->count; ++c )
                m_statistics.hole_spaces += spaces->meshed[ c ] ? 0u : 1u;
            std::vector<std::int32_t> regions( m_tr->slot_count(), 0 );
            for ( index_t t = 0; t < m_tr->slot_count(); ++t )
                if ( m_tr->alive( t ) ) regions[ t ] = spaces->region[ spaces->component[ t ] ];
            const auto is_meshed = [ & ]( index_t t )
            {
                return spaces->meshed[ spaces->component[ t ] ] != 0;
            };
            if ( auto r = m_tr->keep_tetrahedra( is_meshed ); !r )
                return invalid_after( "the removal of the outside", r.error().message );
            const std::vector<std::uint64_t> edges = unmeshed_edges( spaces->left_out );
            if ( m_options.region_seeds.empty() && !edges.empty() ) return segment_outside( edges.front() );
            for ( const support::triple& f : spaces->left_out ) m_faces.erase( f );
            for ( const std::uint64_t k : edges ) m_edges.erase( k );
            return detail::meshed_domain{
                { std::move( *m_tr ), std::move( m_faces ), std::move( m_edges ), std::move( regions ) },
                std::move( m_surface ),
                !m_options.region_seeds.empty() };
        }

        std::vector<std::uint64_t> generation::unmeshed_edges( std::span<const support::triple> left_out ) const
        {
            // All others are edges of triangles that border a meshed space.
            std::vector<std::uint64_t> edges;
            for ( const auto& [ k, segment ] : m_edges )
                if ( m_surface.given_segment( segment ) ) edges.push_back( k );
            for ( const support::triple& f : left_out )
                for ( std::size_t e = 0; e < 3; ++e )
                    edges.push_back( editing::edge_key( f[ e ], f[ ( e + 1 ) % 3 ] ) );
            std::erase_if( edges,
                           [ & ]( std::uint64_t k )
                           {
                               const auto [ u, v ] = editing::edge_vertices( k );
                               return m_edges.count( k ) == 0 || m_tr->has_edge( u, v );
                           } );
            return edges;
        }

        std::unexpected<error> generation::segment_outside( std::uint64_t edge ) const
        {
            const index_t s = m_surface.given_segment( m_edges.at( edge ) ).value();
            return std::unexpected(
                error{ error_code::invalid_input,
                       "input segment " + std::to_string( s ) +
                           " does not lie in a meshed space (give region seeds to mesh the space it lies in)",
                       failure_stage::region_classification,
                       { s } } );
        }

        result<generate_result> generation::refine_and_finish( detail::meshed_domain domain )
        {
            const std::optional<refinement_options>& refinement = m_options.refinement;
            const size_field field = refinement ? refinement->size : size_field{};
            const sizing::size_evaluator size( field, domain.mesh.region_borders() );
            const double kept_ratio = refinement ? refinement->max_radius_edge_ratio : 0.0;
            const editing::target_measure kept_size =
                refinement ? editing::target_measure( &size ) : editing::target_measure();
            refine::refine_statistics refined;
            if ( refinement )
            {
                auto r = detail::refine_domain( domain, *refinement, size, m_options.threads,
                                                m_monitor.begin( progress_stage::refinement ) );
                if ( !r ) return std::unexpected( r.error() );
                refined = std::move( *r );
                m_watch.lap( m_statistics.timings.refinement );
            }
            auto out =
                detail::finish( std::move( domain ),
                                detail::make_improvement_options( m_options.optimization, m_options.repair_rounding,
                                                                  kept_ratio, kept_size, m_options.threads ),
                                m_options.threads, "generate", m_monitor, m_statistics );
            if ( !out ) return out;
            detail::store_refinement_results( out->statistics.refinement, out->mesh.diagnostics, refined );
            out->statistics.timings.total = m_watch.total();
            return out;
        }

        result<generate_result> generation::run()
        {
            m_watch.lap( m_statistics.timings.input_validation );
            if ( auto r = tetrahedralize(); !r ) return std::unexpected( r.error() );
            m_watch.lap( m_statistics.timings.delaunay );
            if ( auto r = recover_boundary(); !r ) return std::unexpected( r.error() );
            auto domain = keep_meshed_spaces();
            if ( !domain ) return std::unexpected( domain.error() );
            m_watch.lap( m_statistics.timings.regions );
            return refine_and_finish( std::move( *domain ) );
        }

        // The tolerance as a distance; 0 if exact signs are to be used.
        double merge_distance_for( const surface_mesh_view& surface, const generate_options& options )
        {
            if ( !options.merge_coplanar_facets ) return 0;
            return tetramesh::surface::to_merge_distance( surface.coordinates, options.coplanar_tolerance );
        }

        [[nodiscard]] result<generate_result> generate_checked( const surface_mesh_view& surface,
                                                                const generate_options& options )
        {
            run_context run{ surface, options, { options.on_progress, stages( options ) } };
            if ( auto r = validate_input( run ); !r ) return std::unexpected( r.error() );
            run.merge_distance = merge_distance_for( surface, options );
            const geometry::point_store points = tetramesh::surface::points_with_planes( surface, run.merge_distance );
            if ( points.has_planes() )
            {
                auto r = generation( run, points ).run();
                const bool other_reason = !r && ( r.error().code == error_code::invalid_input ||
                                                  r.error().code == error_code::out_of_memory );
                if ( r || other_reason ) return r;
            }
            auto r = generation( run, geometry::point_store( geometry::to_points( surface.coordinates ) ) ).run();
            if ( r ) r->statistics.exact_fallback = points.has_planes();
            return r;
        }
    } // namespace

    result<generate_result> generate( const surface_mesh_view& surface, const generate_options& options )
    {
        return support::guard( "generate",
                               [ & ]
                               {
                                   return generate_checked( surface, options );
                               } );
    }
} // namespace tetramesh
