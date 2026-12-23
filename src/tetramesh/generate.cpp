#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/improvement.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"
#include "tetramesh/spaces.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/run_monitor.hpp"
#include "tetramesh/support/stopwatch.hpp"
#include "tetramesh/surface/coplanar.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/sizing.hpp>
#include <tetramesh/validation.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using delaunay::triangulation;
        using geometry::point3d;

        error with_stage( error e, failure_stage stage )
        {
            if ( e.stage == failure_stage::unspecified ) e.stage = stage;
            return e;
        }

        error invalid_options( const char* what )
        {
            return error{
                error_code::invalid_input, std::string( "generate: " ) + what, failure_stage::input_validation, {} };
        }

        error invalid_after( const char* what, const std::string& message )
        {
            return error{ error_code::internal_error,
                          std::string( "generate: tetrahedralization invalid after " ) + what + ": " + message,
                          failure_stage::output_validation,
                          {} };
        }

        error input_error( const validation_report& report )
        {
            error e = to_error( report );
            e.stage = failure_stage::input_validation;
            for ( const auto& is : report.issues )
            {
                if ( is.severity == issue_severity::error && e.elements.size() < 1000 )
                    e.elements.push_back( is.elements[ 0 ] );
            }
            return e;
        }

        // `given`: edge key -> first input segment.
        std::vector<constrained::segment> constraint_segments( std::span<const index_t> triangles,
                                                               std::span<const index_t> input_segments,
                                                               std::unordered_map<std::uint64_t, index_t>& given )
        {
            std::vector<constrained::segment> list = constrained::segments_of_triangles( triangles );
            std::unordered_set<std::uint64_t> edges_of_triangles;
            for ( const auto& s : list ) edges_of_triangles.insert( editing::edge_key( s.a, s.b ) );
            for ( std::size_t s = 0; 2 * s + 1 < input_segments.size(); ++s )
            {
                const index_t a = input_segments[ 2 * s ], b = input_segments[ 2 * s + 1 ];
                const auto key = editing::edge_key( a, b );
                if ( !given.emplace( key, static_cast<index_t>( s ) ).second || edges_of_triangles.count( key ) )
                    continue;
                list.push_back( { std::min( a, b ), std::max( a, b ) } );
            }
            return list;
        }

        // A merged group is one facet, named by its first triangle, and the edges inside
        // it are no constraints.
        std::vector<index_t> group_facets( const tetramesh::surface::coplanar_facets& merged,
                                           std::span<const index_t> triangles, editing::face_map& faces,
                                           std::unordered_set<std::uint64_t>& flat_edges )
        {
            std::vector<index_t> first( merged.group_count, invalid_index );
            std::vector<index_t> triangle_facets( merged.triangle_groups.size() );
            for ( std::size_t t = 0; t < triangle_facets.size(); ++t )
            {
                index_t& f = first[ merged.triangle_groups[ t ] ];
                if ( f == invalid_index ) f = static_cast<index_t>( t );
                triangle_facets[ t ] = f;
            }
            for ( auto& [ f, facet ] : faces ) facet = triangle_facets[ facet ];
            flat_edges = tetramesh::surface::inner_edges( triangles, triangle_facets );
            return triangle_facets;
        }

        editing::edge_map subsegment_edges( const std::vector<constrained::segment_chain>& chains,
                                            const std::unordered_set<std::uint64_t>& flat_edges,
                                            const std::unordered_map<std::uint64_t, index_t>& given )
        {
            editing::edge_map edges;
            for ( const auto& ch : chains )
            {
                const auto key = editing::edge_key( ch.seg.a, ch.seg.b );
                if ( flat_edges.count( key ) && !given.count( key ) ) continue;
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                    edges[ editing::edge_key( ch.vertices[ k ], ch.vertices[ k + 1 ] ) ] = { ch.seg.a, ch.seg.b };
            }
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

        std::vector<std::int32_t> group_surface_ids( const tetramesh::surface::coplanar_facets& merged,
                                                     std::span<const std::int32_t> surface_ids )
        {
            std::vector<std::int32_t> group_id( merged.group_count, 0 );
            for ( std::size_t t = 0; t < merged.input_groups.size(); ++t )
                group_id[ merged.input_groups[ t ] ] = surface_ids[ t ];
            std::vector<std::int32_t> ids;
            for ( index_t g : merged.triangle_groups ) ids.push_back( group_id[ g ] );
            return ids;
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

        result<void> check_step_options( const generate_options& options )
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

        // The stages of generate().
        class generation
        {
        public:
            generation( const surface_mesh_view& surface, const generate_options& options )
                : m_surface( surface ), m_options( options ), m_monitor( options.on_progress, stages( options ) )
            {
            }

            result<generate_result> run();

        private:
            static support::run_monitor::stages stages( const generate_options& options );
            result<void> validate_input();
            // Replaces m_triangles and m_facet_ids by the merged groups.
            void merge_coplanar();
            result<void> tetrahedralize();
            result<void> recover_boundary();
            // Connected spaces, their nesting and the regions.
            result<void> classify();
            // Without seeds, every segment must lie in a meshed space.
            result<void> check_segments_meshed() const;
            // Refinement, optimization and the repair of rounding.
            result<void> refine_and_optimize();
            // The part of it that changes the tetrahedra.
            result<void> change_tetrahedra( editing::working_mesh mesh );
            result<generate_result> output();

            [[nodiscard]] editing::tetrahedron_space space( index_t t ) const
            {
                const std::uint32_t c = m_spaces.component[ t ];
                return { m_spaces.meshed[ c ], m_spaces.region[ c ] };
            }
            [[nodiscard]] bool is_edge_meshed( index_t u, index_t v ) const;
            [[nodiscard]] bool has_rounding_inversions() const;
            // The output is a subset of this triangulation, so if it is valid, no
            // tetrahedra overlap.
            [[nodiscard]] result<void> check_structure( const char* after );

            const surface_mesh_view& m_surface;
            const generate_options& m_options;
            support::run_monitor m_monitor;
            support::stopwatch m_watch;
            generate_timings m_times;

            std::vector<point3d> m_points;
            tetramesh::surface::coplanar_facets m_merged;
            std::vector<std::int32_t> m_merged_ids;
            std::span<const index_t> m_triangles;
            std::span<const std::int32_t> m_facet_ids; // surface id per triangle (may be empty)

            std::optional<triangulation> m_tr;
            editing::face_map m_faces;
            editing::edge_map m_edges;
            std::vector<index_t> m_triangle_facets;                      // empty: each triangle its own
            std::unordered_map<std::uint64_t, index_t> m_given_segments; // edge key -> first input segment
            detail::space_classification m_spaces;

            generate_statistics m_recovered;
            refine::refine_statistics m_refined;
            detail::improvement m_improved;
        };

        support::run_monitor::stages generation::stages( const generate_options& options )
        {
            return { { progress_stage::input_validation, 0.04 },
                     { progress_stage::tetrahedralization, 0.03 },
                     { progress_stage::boundary_recovery, 0.08 },
                     { progress_stage::refinement, options.refinement.enabled ? 0.55 : 0.0 },
                     { progress_stage::optimization, options.optimization.enabled ? 0.2 : 0.0 },
                     { progress_stage::output, 0.1 } };
        }

        result<void> generation::validate_input()
        {
            m_monitor.begin( progress_stage::input_validation );
            validation_options vo;
            vo.plc = m_options.plc;
            const auto report = validate_surface( m_surface, vo );
            if ( !report ) return with_stage( report.error(), failure_stage::input_validation );
            if ( !report->is_valid() ) return input_error( *report );
            m_points = geometry::to_points( m_surface.coordinates );
            m_triangles = m_surface.triangles;
            m_facet_ids = m_surface.surface_ids;
            return {};
        }

        void generation::merge_coplanar()
        {
            const geometry::point_store input( m_points );
            m_merged = tetramesh::surface::retriangulate_coplanar( input, m_surface.triangles, m_surface.surface_ids,
                                                                   m_surface.segments );
            m_triangles = m_merged.triangles;
            if ( m_surface.surface_ids.empty() ) return;
            m_merged_ids = group_surface_ids( m_merged, m_surface.surface_ids );
            m_facet_ids = m_merged_ids;
        }

        result<void> generation::tetrahedralize()
        {
            delaunay::delaunay_options dopt;
            dopt.threads = m_options.threads;
            dopt.progress = m_monitor.begin( progress_stage::tetrahedralization );
            auto built = triangulation::build( m_points, dopt );
            if ( !built ) return with_stage( built.error(), failure_stage::delaunay );
            m_tr.emplace( std::move( *built ) );
            return {};
        }

        result<void> generation::recover_boundary()
        {
            const support::progress_scope progress = m_monitor.begin( progress_stage::boundary_recovery );
            // Take the diagonals the tetrahedralization already has.
            if ( m_options.merge_coplanar_facets ) tetramesh::surface::match_inner_edges( *m_tr, m_merged );
            const std::vector<constrained::segment> list =
                constraint_segments( m_triangles, m_surface.segments, m_given_segments );
            constrained::segment_recovery_options segment_options;
            segment_options.progress = progress.part( 0, 0.5 );
            const auto segments = constrained::recover_segments( *m_tr, list, segment_options );
            if ( !segments ) return with_stage( segments.error(), failure_stage::segment_recovery );
            m_watch.lap( m_times.segment_recovery );
            constrained::facet_recovery_options facet_options;
            facet_options.progress = progress.part( 0.5, 1 );
            auto facets = constrained::recover_facets( *m_tr, m_triangles, *segments, facet_options );
            if ( !facets ) return with_stage( facets.error(), failure_stage::facet_recovery );
            m_watch.lap( m_times.facet_recovery );
            if ( auto r = check_structure( "boundary recovery" ); !r ) return r;

            m_recovered.recovery.missing_segments = segments->statistics.initially_missing;
            m_recovered.recovery.missing_facets = facets->statistics.initially_missing;
            m_recovered.recovery.cavity_expansions = facets->statistics.expansions;
            m_faces = take_faces( *facets );
            std::unordered_set<std::uint64_t> flat_edges;
            if ( m_options.merge_coplanar_facets )
                m_triangle_facets = group_facets( m_merged, m_triangles, m_faces, flat_edges );
            m_edges = subsegment_edges( segments->chains, flat_edges, m_given_segments );
            return {};
        }

        result<void> generation::check_structure( const char* after )
        {
            m_monitor.check();
            const auto check =
                delaunay::check_triangulation( *m_tr, delaunay::check_level::structure, m_options.threads );
            if ( !check.ok ) return invalid_after( after, check.message );
            return {};
        }

        result<void> generation::classify()
        {
            m_monitor.check();
            auto spaces = detail::classify_spaces( *m_tr, m_faces, m_options.region_seeds, m_options.plc );
            if ( !spaces ) return spaces.error();
            m_spaces = std::move( *spaces );
            return {};
        }

        bool generation::is_edge_meshed( index_t u, index_t v ) const
        {
            std::vector<index_t> star;
            m_tr->star( u, star );
            return std::any_of( star.begin(), star.end(),
                                [ & ]( index_t t )
                                {
                                    return editing::has_vertex( m_tr->tet( t ).v, v ) && space( t ).meshed;
                                } );
        }

        result<void> generation::check_segments_meshed() const
        {
            for ( const auto& [ k, segment ] : m_edges )
            {
                const auto it = m_given_segments.find( editing::edge_key( segment[ 0 ], segment[ 1 ] ) );
                const auto [ u, v ] = editing::edge_vertices( k );
                if ( it == m_given_segments.end() || is_edge_meshed( u, v ) ) continue;
                return error{ error_code::invalid_input,
                              "input segment " + std::to_string( it->second ) +
                                  " does not lie in a meshed space (give region seeds to mesh the space it lies in)",
                              failure_stage::region_classification,
                              { it->second } };
            }
            return {};
        }

        bool generation::has_rounding_inversions() const
        {
            const geometry::point_store& s = m_tr->store();
            for ( index_t t = 0; t < m_tr->slot_count(); ++t )
            {
                if ( !m_tr->alive( t ) || m_tr->is_ghost( t ) || !space( t ).meshed ) continue;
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
            std::vector<char> meshed;
            std::vector<std::int32_t> region;
            editing::working_mesh mesh{ *m_tr, m_faces, m_edges, meshed, region };
            mesh.ensure_slots();
            for ( index_t t = 0; t < m_tr->slot_count(); ++t )
                if ( m_tr->alive( t ) && !m_tr->is_ghost( t ) ) mesh.set_space( t, space( t ) );
            m_monitor.check();
            m_watch.lap( m_times.regions );
            if ( auto r = change_tetrahedra( mesh ); !r )
                return with_stage( r.error(), failure_stage::output_validation );
            if ( auto r = check_structure( "refinement or optimization" ); !r ) return r;
            return classify();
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
                ro.triangle_facets = m_triangle_facets;
                ro.segments = segments;
                ro.progress = m_monitor.begin( progress_stage::refinement );
                auto r = refine::refine( mesh, m_triangles, ro );
                if ( !r ) return r.error();
                m_refined = std::move( *r );
                m_watch.lap( m_times.refinement );
            }
            const auto improved =
                detail::improve( mesh,
                                 detail::make_improvement_options( m_options.optimization, m_options.repair_rounding,
                                                                   kept_ratio, kept_size, m_options.threads ),
                                 m_monitor.begin( progress_stage::optimization ) );
            if ( !improved ) return improved.error();
            m_improved = *improved;
            m_times.optimization = improved->optimization_seconds;
            m_times.rounding_repair = improved->repair_seconds;
            m_watch.skip();
            return {};
        }

        result<generate_result> generation::output()
        {
            m_monitor.begin( progress_stage::output );
            auto built = detail::build_tet_mesh(
                *m_tr, m_surface.coordinates,
                [ & ]( index_t t )
                {
                    return space( t );
                },
                m_faces, m_facet_ids, m_options.plc );
            if ( !built )
                return error{ error_code::internal_error,
                              "generate: " + built.error().message,
                              failure_stage::output_validation,
                              {} };
            generate_result out = std::move( *built );
            detail::store_segment_edges( out.mesh, m_edges, m_given_segments,
                                         [ & ]( index_t u, index_t v )
                                         {
                                             return is_edge_meshed( u, v );
                                         } );
            if ( m_options.merge_coplanar_facets )
            {
                out.mesh.surface_triangles = std::move( m_merged.triangles );
                out.mesh.surface_triangle_groups = std::move( m_merged.triangle_groups );
                out.mesh.input_triangle_groups = std::move( m_merged.input_groups );
            }
            out.statistics.recovery = m_recovered.recovery;
            for ( std::uint32_t c = 1; c < m_spaces.count; ++c )
                out.statistics.hole_spaces += m_spaces.meshed[ c ] ? 0u : 1u;
            detail::store_refinement_results( out.statistics.refinement, out.mesh.diagnostics, m_refined );
            detail::store_optimization_results( out.statistics, m_improved );
            // Free the memory before the check of the output.
            m_tr.reset();
            m_faces = {};
            m_spaces = {};
            m_watch.lap( m_times.output );
            m_monitor.check();
            auto checked = detail::check_output( out.mesh, m_surface, m_options.threads,
                                                 !m_options.region_seeds.empty(), "generate" );
            m_watch.lap( m_times.output_validation );
            if ( !checked ) return checked.error();
            m_times.total = m_watch.total();
            out.statistics.timings = m_times;
            return out;
        }

        result<generate_result> generation::run()
        {
            if ( auto r = validate_input(); !r ) return r.error();
            if ( m_options.merge_coplanar_facets ) merge_coplanar();
            m_watch.lap( m_times.input_validation );
            if ( auto r = tetrahedralize(); !r ) return r.error();
            m_watch.lap( m_times.delaunay );
            if ( auto r = recover_boundary(); !r ) return r.error();
            if ( auto r = classify(); !r ) return r.error();
            if ( m_options.region_seeds.empty() )
                if ( auto r = check_segments_meshed(); !r ) return r.error();
            if ( auto r = refine_and_optimize(); !r ) return r.error();
            m_watch.lap( m_times.regions );
            return output();
        }
    } // namespace

    result<generate_result> generate( const surface_mesh_view& surface, const generate_options& options )
    {
        return support::guard( "generate",
                               [ & ]
                               {
                                   return generation( surface, options ).run();
                               } );
    }
} // namespace tetramesh
