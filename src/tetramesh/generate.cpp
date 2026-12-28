#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/improvement.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/surface_facets.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/spaces.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/run_monitor.hpp"
#include "tetramesh/support/stopwatch.hpp"
#include "tetramesh/surface/find_planes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/sizing.hpp>
#include <tetramesh/validation.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using delaunay::triangulation;
        using geometry::point3d;

        std::unexpected<error> with_stage( error e, failure_stage stage )
        {
            if ( e.stage == failure_stage::unspecified ) e.stage = stage;
            return std::unexpected( std::move( e ) );
        }

        std::unexpected<error> invalid_options( const char* what )
        {
            return std::unexpected( error{
                error_code::invalid_input, std::string( "generate: " ) + what, failure_stage::input_validation, {} } );
        }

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

        // The edges of the facets and the input segments. `given`: edge key -> first input segment.
        std::vector<constrained::segment> constraint_segments( const detail::surface_facets& facets,
                                                               std::span<const index_t> input_segments,
                                                               std::unordered_map<std::uint64_t, index_t>& given )
        {
            for ( std::size_t s = 0; 2 * s + 1 < input_segments.size(); ++s )
                given.emplace( editing::edge_key( input_segments[ 2 * s ], input_segments[ 2 * s + 1 ] ),
                               static_cast<index_t>( s ) );
            std::vector<constrained::segment> list = constrained::segments_of_triangles( facets.triangles() );
            const std::unordered_set<std::uint64_t> flat_edges = facets.flat_edges();
            std::unordered_set<std::uint64_t> listed;
            std::erase_if( list,
                           [ & ]( const constrained::segment& s )
                           {
                               const auto key = editing::edge_key( s.a, s.b );
                               if ( flat_edges.count( key ) != 0 && given.count( key ) == 0 ) return true;
                               listed.insert( key );
                               return false;
                           } );
            for ( std::size_t s = 0; 2 * s + 1 < input_segments.size(); ++s )
            {
                const index_t a = input_segments[ 2 * s ], b = input_segments[ 2 * s + 1 ];
                if ( listed.insert( editing::edge_key( a, b ) ).second )
                    list.push_back( { std::min( a, b ), std::max( a, b ) } );
            }
            return list;
        }

        editing::edge_map subsegment_edges( const std::vector<constrained::segment_chain>& chains )
        {
            editing::edge_map edges;
            for ( const auto& ch : chains )
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                    edges[ editing::edge_key( ch.vertices[ k ], ch.vertices[ k + 1 ] ) ] = { ch.seg.a, ch.seg.b };
            return edges;
        }

        std::vector<index_t> segment_pairs( const std::unordered_map<std::uint64_t, index_t>& given )
        {
            std::vector<std::pair<index_t, std::uint64_t>> by_index;
            for ( const auto& [ key, s ] : given ) by_index.push_back( { s, key } );
            std::sort( by_index.begin(), by_index.end() );
            std::vector<index_t> pairs;
            for ( const auto& [ s, key ] : by_index )
                for ( const index_t v : editing::edge_vertices( key ) ) pairs.push_back( v );
            return pairs;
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

        [[nodiscard]] result<void> check_step_options( const generate_options& options )
        {
            if ( options.refinement.enabled )
            {
                if ( auto r = check_size_field( options.refinement.size ); !r )
                    return with_stage( r.error(), failure_stage::input_validation );
                if ( !( options.refinement.feature_size_factor >= 0 ) ||
                     !std::isfinite( options.refinement.feature_size_factor ) )
                    return invalid_options( "refinement.feature_size_factor must be finite and not negative" );
            }
            if ( !detail::is_dihedral_target( options.optimization.min_dihedral_deg ) )
                return invalid_options( "optimization.min_dihedral_deg must be in [0, 90]" );
            return {};
        }

        support::run_monitor::stages stages( const generate_options& options )
        {
            return { { progress_stage::input_validation, 0.04 },
                     { progress_stage::tetrahedralization, 0.03 },
                     { progress_stage::boundary_recovery, 0.08 },
                     { progress_stage::refinement, options.refinement.enabled ? 0.55 : 0.0 },
                     { progress_stage::optimization, options.optimization.enabled ? 0.2 : 0.0 },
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
            const double tolerance = run.options.coplanar_tolerance;
            if ( !( tolerance >= 0 && tolerance <= 1e-3 ) )
                return invalid_options( "coplanar_tolerance must be in [0, 1e-3]" );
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
                : m_surface( run.surface ), m_options( run.options ), m_monitor( run.monitor ), m_watch( run.watch ),
                  m_merge_distance( run.merge_distance ), m_input( points ),
                  m_facets( points, run.surface, run.options.merge_coplanar_facets )
            {
                m_times.input_validation = run.input_validation;
            }

            [[nodiscard]] result<generate_result> run();

        private:
            [[nodiscard]] result<void> tetrahedralize();
            [[nodiscard]] result<void> recover_boundary();
            // Finds the connected spaces, their nesting and the regions. Leaves only the tetrahedra
            // of the meshed spaces, with their constraints.
            [[nodiscard]] result<void> keep_meshed_spaces();
            // The constraint edges outside the meshed spaces. Without seeds, there may be none.
            [[nodiscard]] std::vector<std::uint64_t> unmeshed_edges( std::span<const support::triple> left_out ) const;
            [[nodiscard]] std::unexpected<error> segment_outside( std::uint64_t edge ) const;
            // Refinement, optimization and the repair of rounding.
            [[nodiscard]] result<void> refine_and_optimize();
            // The part of it that changes the tetrahedra.
            [[nodiscard]] result<void> change_tetrahedra( editing::working_mesh mesh );
            [[nodiscard]] result<generate_result> output();

            [[nodiscard]] bool has_rounding_inversions() const;
            // Finds errors of a stage early. That no tetrahedra overlap is confirmed at the end, by
            // validate_mesh().
            [[nodiscard]] result<void> check_structure( delaunay::check_level level, const char* after );

            const surface_mesh_view& m_surface;
            const generate_options& m_options;
            support::run_monitor& m_monitor;
            support::stopwatch& m_watch;
            double m_merge_distance;
            generate_timings m_times;

            const geometry::point_store& m_input;
            detail::surface_facets m_facets;

            std::optional<triangulation> m_tr;
            editing::face_map m_faces;
            editing::edge_map m_edges;
            std::unordered_map<std::uint64_t, index_t> m_given_segments; // edge key -> first input segment
            std::vector<std::int32_t> m_region; // per tetrahedron slot, once only meshed spaces are left
            std::size_t m_hole_spaces = 0;

            generate_statistics m_recovered;
            refine::refine_statistics m_refined;
            detail::improvement m_improved;
        };

        result<void> generation::tetrahedralize()
        {
            delaunay::delaunay_options dopt;
            dopt.threads = m_options.threads;
            dopt.progress = m_monitor.begin( progress_stage::tetrahedralization );
            dopt.planes = m_input.shared_planes();
            const std::vector<point3d> points = geometry::to_points( m_surface.coordinates );
            auto built = triangulation::build( points, dopt );
            if ( !built ) return with_stage( built.error(), failure_stage::delaunay );
            m_tr.emplace( std::move( *built ) );
            // Only signs that are not exact can contradict each other.
            return m_input.has_planes()
                       ? check_structure( delaunay::check_level::structure, "the first tetrahedralization" )
                       : result<void>();
        }

        result<void> generation::recover_boundary()
        {
            const support::progress_scope progress = m_monitor.begin( progress_stage::boundary_recovery );
            const std::vector<constrained::segment> list =
                constraint_segments( m_facets, m_surface.segments, m_given_segments );
            constrained::segment_recovery_options segment_options;
            segment_options.progress = progress.part( 0, 0.5 );
            segment_options.threads = m_options.threads;
            // Signs that contradict each other can ask for more and more points.
            if ( m_input.has_planes() ) segment_options.max_steiner_points = 8 * list.size() + 1024;
            const auto segments = constrained::recover_segments( *m_tr, list, segment_options );
            if ( !segments ) return with_stage( segments.error(), failure_stage::segment_recovery );
            m_watch.lap( m_times.segment_recovery );
            constrained::facet_recovery_options facet_options;
            facet_options.progress = progress.part( 0.5, 1 );
            facet_options.threads = m_options.threads;
            auto facets = constrained::recover_facets( *m_tr, m_facets.triangles(), m_facets.facet_of_triangle(),
                                                       *segments, facet_options );
            if ( !facets ) return with_stage( facets.error(), failure_stage::facet_recovery );
            m_watch.lap( m_times.facet_recovery );
            if ( auto r = check_structure( delaunay::check_level::neighbors, "boundary recovery" ); !r ) return r;

            m_recovered.recovery.missing_segments = segments->statistics.initially_missing;
            m_recovered.recovery.missing_facets = facets->statistics.initially_missing;
            m_recovered.recovery.steiner_points =
                segments->statistics.steiner_points + facets->statistics.steiner_points;
            m_faces = take_faces( *facets );
            m_edges = subsegment_edges( segments->chains );
            return {};
        }

        result<void> generation::check_structure( delaunay::check_level level, const char* after )
        {
            m_monitor.check();
            const auto check = delaunay::check_triangulation( *m_tr, level, m_options.threads );
            if ( !check.ok ) return invalid_after( after, check.message );
            return {};
        }

        result<void> generation::keep_meshed_spaces()
        {
            m_monitor.check();
            const auto spaces =
                detail::classify_spaces( *m_tr, m_faces, m_options.region_seeds, m_options.plc, m_options.threads );
            if ( !spaces ) return std::unexpected( spaces.error() );
            for ( std::uint32_t c = detail::outside_component + 1; c < spaces->count; ++c )
                m_hole_spaces += spaces->meshed[ c ] ? 0u : 1u;
            m_region.assign( m_tr->slot_count(), 0 );
            for ( index_t t = 0; t < m_tr->slot_count(); ++t )
                if ( m_tr->alive( t ) ) m_region[ t ] = spaces->region[ spaces->component[ t ] ];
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
            m_watch.lap( m_times.regions );
            return {};
        }

        std::vector<std::uint64_t> generation::unmeshed_edges( std::span<const support::triple> left_out ) const
        {
            // All others are edges of triangles that border a meshed space.
            std::vector<std::uint64_t> edges;
            for ( const auto& [ k, segment ] : m_edges )
                if ( m_given_segments.count( editing::edge_key( segment[ 0 ], segment[ 1 ] ) ) != 0 )
                    edges.push_back( k );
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
            const editing::input_segment segment = m_edges.at( edge );
            const index_t s = m_given_segments.at( editing::edge_key( segment[ 0 ], segment[ 1 ] ) );
            return std::unexpected(
                error{ error_code::invalid_input,
                       "input segment " + std::to_string( s ) +
                           " does not lie in a meshed space (give region seeds to mesh the space it lies in)",
                       failure_stage::region_classification,
                       { s } } );
        }

        bool generation::has_rounding_inversions() const
        {
            const geometry::point_store& s = m_tr->store();
            for ( index_t t = 0; t < m_tr->slot_count(); ++t )
            {
                if ( !m_tr->alive( t ) || m_tr->is_ghost( t ) ) continue;
                const auto& v = m_tr->tet( t ).v;
                if ( geometry::orient3d( s.approx( v[ 0 ] ), s.approx( v[ 1 ] ), s.approx( v[ 2 ] ),
                                         s.approx( v[ 3 ] ) ) != geometry::sign::positive )
                    return true;
            }
            return false;
        }

        result<void> generation::refine_and_optimize()
        {
            if ( !m_options.refinement.enabled && !m_options.optimization.enabled &&
                 !( m_options.repair_rounding && has_rounding_inversions() ) )
                return {};
            if ( auto r = check_step_options( m_options ); !r ) return r;
            editing::working_mesh mesh{ *m_tr, m_faces, m_edges, m_region };
            mesh.ensure_slots();
            m_monitor.check();
            if ( auto r = change_tetrahedra( mesh ); !r )
                return with_stage( r.error(), failure_stage::output_validation );
            return check_structure( delaunay::check_level::neighbors, "refinement or optimization" );
        }

        result<void> generation::change_tetrahedra( editing::working_mesh mesh )
        {
            const refinement_options& refinement = m_options.refinement;
            const sizing::size_evaluator size( refinement.size, mesh.region_borders() );
            const double kept_ratio = refinement.enabled ? refinement.max_radius_edge_ratio : 0.0;
            const editing::target_measure kept_size =
                refinement.enabled ? editing::target_measure( &size ) : editing::target_measure();
            if ( refinement.enabled )
            {
                const std::vector<index_t> segments = segment_pairs( m_given_segments );
                refine::refine_options ro = detail::refiner_options( refinement, &size, m_options.threads );
                ro.triangle_facets = m_facets.facet_of_triangle();
                ro.segments = segments;
                ro.progress = m_monitor.begin( progress_stage::refinement );
                auto r = refine::refine( mesh, m_facets.triangles(), ro );
                if ( !r ) return std::unexpected( r.error() );
                m_refined = std::move( *r );
                m_watch.lap( m_times.refinement );
            }
            const auto improved =
                detail::improve( mesh,
                                 detail::make_improvement_options( m_options.optimization, m_options.repair_rounding,
                                                                   kept_ratio, kept_size, m_options.threads ),
                                 m_monitor.begin( progress_stage::optimization ) );
            if ( !improved ) return std::unexpected( improved.error() );
            m_improved = *improved;
            m_times.optimization = improved->optimization_seconds;
            m_times.rounding_repair = improved->repair_seconds;
            m_watch.skip();
            return {};
        }

        result<generate_result> generation::output()
        {
            m_monitor.begin( progress_stage::output );
            auto built = detail::build_tet_mesh( *m_tr, m_surface.coordinates, m_region, m_faces,
                                                 m_facets.surface_ids(), m_options.plc );
            if ( !built )
                return std::unexpected( error{ error_code::internal_error,
                                               "generate: " + built.error().message,
                                               failure_stage::output_validation,
                                               {} } );
            generate_result out = std::move( *built );
            detail::store_segment_edges( out.mesh, m_edges, m_given_segments );
            m_facets.store( out.mesh );
            if ( m_input.has_planes() ) out.mesh.coplanar_tolerance = m_merge_distance;
            out.statistics.recovery = m_recovered.recovery;
            out.statistics.hole_spaces = m_hole_spaces;
            detail::store_refinement_results( out.statistics.refinement, out.mesh.diagnostics, m_refined );
            detail::store_optimization_results( out.statistics, m_improved );
            // Free the memory before the check of the output.
            m_tr.reset();
            m_faces = {};
            m_watch.lap( m_times.output );
            m_monitor.check();
            auto checked = detail::check_output( out.mesh, m_surface, m_options.threads,
                                                 !m_options.region_seeds.empty(), "generate" );
            m_watch.lap( m_times.output_validation );
            if ( !checked ) return std::unexpected( checked.error() );
            m_times.total = m_watch.total();
            out.statistics.timings = m_times;
            return out;
        }

        result<generate_result> generation::run()
        {
            m_watch.lap( m_times.input_validation );
            if ( auto r = tetrahedralize(); !r ) return std::unexpected( r.error() );
            m_watch.lap( m_times.delaunay );
            if ( auto r = recover_boundary(); !r ) return std::unexpected( r.error() );
            if ( auto r = keep_meshed_spaces(); !r ) return std::unexpected( r.error() );
            if ( auto r = refine_and_optimize(); !r ) return std::unexpected( r.error() );
            m_watch.lap( m_times.regions );
            return output();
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
