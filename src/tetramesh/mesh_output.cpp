#include "tetramesh/mesh_output.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/mesh_validation.hpp>

#include <algorithm>
#include <string>
#include <tuple>
#include <unordered_set>

namespace tetramesh::detail
{
    namespace
    {
        steiner_point steiner_point_of( const geometry::point_store& store, index_t v )
        {
            steiner_point out;
            switch ( store.kind( v ) )
            {
            case geometry::point_kind::segment:
            {
                const auto& q = store.segment_point( v );
                out.kind = steiner_kind::segment;
                out.a = q.a;
                out.b = q.b;
                out.t = q.t;
                break;
            }
            case geometry::point_kind::facet:
            {
                const auto& q = store.facet_point_of( v );
                out.kind = steiner_kind::facet;
                out.a = q.a;
                out.b = q.b;
                out.c = q.c;
                out.t = q.t;
                out.s = q.s;
                break;
            }
            default:
                out.kind = steiner_kind::interior;
                break;
            }
            return out;
        }

        class mesh_builder
        {
        public:
            mesh_builder( const delaunay::triangulation& tr, space_function space ) : m_tr( tr ), m_space( space ) {}

            void add_vertices( std::span<const double> input_coordinates );
            void add_tetrahedra();
            result<void> add_faces( const editing::face_map& constraint_faces, std::span<const std::int32_t> facet_ids,
                                    bool interior_faces );
            generate_result finish();

        private:
            const delaunay::triangulation& m_tr;
            space_function m_space;
            std::vector<index_t> m_output_id; // per tetrahedron slot
            generate_result m_out;
        };

        void mesh_builder::add_vertices( std::span<const double> input_coordinates )
        {
            const geometry::point_store& store = m_tr.store();
            tet_mesh& out = m_out.mesh;
            out.input_vertex_count = store.input_count();
            out.coordinates.assign( input_coordinates.begin(), input_coordinates.end() );
            for ( auto v = static_cast<index_t>( store.input_count() ); v < store.size(); ++v )
            {
                out.steiner_points.push_back( steiner_point_of( store, v ) );
                const geometry::point3d& p = store.approx( v );
                out.coordinates.insert( out.coordinates.end(), { p[ 0 ], p[ 1 ], p[ 2 ] } );
            }
        }

        void mesh_builder::add_tetrahedra()
        {
            const geometry::point_store& store = m_tr.store();
            tet_mesh& out = m_out.mesh;
            m_output_id.assign( m_tr.slot_count(), invalid_index );
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                if ( !m_tr.alive( t ) || m_tr.is_ghost( t ) ) continue;
                const editing::tetrahedron_space space = m_space( t );
                if ( !space.meshed ) continue;
                m_output_id[ t ] = static_cast<index_t>( out.tetrahedron_regions.size() );
                out.tetrahedron_regions.push_back( space.region );
                const auto& v = m_tr.tet( t ).v;
                out.tetrahedra.insert( out.tetrahedra.end(), v.begin(), v.end() );
                if ( geometry::orient3d( store.approx( v[ 0 ] ), store.approx( v[ 1 ] ), store.approx( v[ 2 ] ),
                                         store.approx( v[ 3 ] ) ) != geometry::sign::positive )
                    ++m_out.statistics.rounding.inverted_after;
            }
        }

        result<void> mesh_builder::add_faces( const editing::face_map& constraint_faces,
                                              std::span<const std::int32_t> facet_ids, bool interior_faces )
        {
            tet_mesh& out = m_out.mesh;
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                const index_t id = m_output_id[ t ];
                if ( id == invalid_index ) continue;
                const auto& tet = m_tr.tet( t );
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t neighbor = m_output_id[ tet.neighbor( i ) ];
                    out.neighbors.push_back( neighbor );
                    const bool interior = neighbor != invalid_index &&
                                          out.tetrahedron_regions[ neighbor ] == out.tetrahedron_regions[ id ];
                    if ( interior && !interior_faces ) continue;
                    const support::triple f = support::inward_face( tet.v, i );
                    const auto facet = constraint_faces.find( support::sorted( f ) );
                    if ( facet == constraint_faces.end() )
                    {
                        if ( interior ) continue;
                        return error{ error_code::internal_error,
                                      "a meshed tetrahedron borders a hole across a non-input face" };
                    }
                    const support::triple outward = support::reversed( f );
                    out.boundary_triangles.insert( out.boundary_triangles.end(), outward.begin(), outward.end() );
                    out.boundary_triangle_sources.push_back( facet->second );
                    out.boundary_triangle_surface_ids.push_back( facet_ids.empty() ? 0 : facet_ids[ facet->second ] );
                    out.boundary_triangle_tetrahedra.push_back( id );
                }
            }
            return {};
        }

        generate_result mesh_builder::finish()
        {
            const tet_mesh& out = m_out.mesh;
            generate_statistics& st = m_out.statistics;
            st.input_vertices = out.input_vertex_count;
            st.steiner_points = out.steiner_points.size();
            st.tetrahedra = out.tetrahedron_regions.size();
            st.regions =
                std::unordered_set<std::int32_t>( out.tetrahedron_regions.begin(), out.tetrahedron_regions.end() )
                    .size();
            return std::move( m_out );
        }
    } // namespace

    result<generate_result> build_tet_mesh( const delaunay::triangulation& tr,
                                            std::span<const double> input_coordinates, space_function space,
                                            const editing::face_map& constraint_faces,
                                            std::span<const std::int32_t> facet_ids, bool interior_faces )
    {
        mesh_builder builder( tr, space );
        builder.add_vertices( input_coordinates );
        builder.add_tetrahedra();
        if ( auto r = builder.add_faces( constraint_faces, facet_ids, interior_faces ); !r ) return r.error();
        return builder.finish();
    }

    void store_refinement_results( refinement_statistics& to, mesh_diagnostics& diagnostics,
                                   refine::refine_statistics& from )
    {
        to.segment_points = from.segment_points;
        to.facet_points = from.facet_points;
        to.interior_points = from.interior_points;
        to.rejected = from.rejected;
        to.unsplittable = from.unsplittable;
        to.flips = from.flips;
        to.parallel_rounds = from.parallel_rounds;
        to.round_insertions = from.round_insertions;
        to.round_boundary_points = from.round_boundary_points;
        to.round_deferred = from.round_deferred;
        to.budget_exhausted = from.budget_exhausted;
        to.point_budget = from.point_budget;
        to.feature_floor = from.feature_floor;
        to.protected_skips = from.protected_skips;
        to.protected_insertions = from.protected_insertions;
        diagnostics.protected_vertices = std::move( from.protected_vertex_ids );
        diagnostics.protected_radii = std::move( from.protected_radii );
        diagnostics.protected_segments = std::move( from.protected_segment_ids );
        diagnostics.protected_segment_radii = std::move( from.protected_segment_radii );
        diagnostics.feature_size = std::move( from.feature_size );
    }

    void store_optimization_results( generate_statistics& to, const optimize::optimize_statistics& from,
                                     std::size_t inverted_before_repair, std::size_t rounding_repair_points )
    {
        to.optimization.passes = from.passes;
        to.optimization.face_removals = from.face_removals;
        to.optimization.edge_removals = from.edge_removals;
        to.optimization.smoothed = from.smoothed;
        to.optimization.boundary_smoothed = from.boundary_smoothed;
        to.optimization.insertions = from.insertions;
        to.optimization.parallel_rounds = from.parallel_rounds;
        to.optimization.round_changes = from.round_changes;
        to.optimization.min_dihedral_before = from.min_dihedral_before;
        to.optimization.min_dihedral_after = from.min_dihedral_after;
        to.rounding.inverted_before_repair = inverted_before_repair;
        to.rounding.repair_points = rounding_repair_points;
    }

    void store_segment_edges( tet_mesh& out, const editing::edge_map& constraint_edges,
                              const std::unordered_map<std::uint64_t, index_t>& given_segments,
                              support::function_ref<bool( index_t, index_t )> on_meshed )
    {
        if ( given_segments.empty() ) return;
        const std::size_t n = out.input_vertex_count;
        // Position of x along the segment from a to b (a < b).
        const auto position = [ & ]( index_t x, index_t a, index_t b )
        {
            if ( x == a ) return 0.0;
            if ( x == b ) return 1.0;
            const steiner_point& p = out.steiner_points[ x - n ];
            return p.a == a ? p.t : 1.0 - p.t;
        };
        std::vector<std::tuple<index_t, double, index_t, index_t>> edges; // Along the segment ab.
        for ( const auto& [ k, seg ] : constraint_edges )
        {
            const auto it = given_segments.find( editing::edge_key( seg[ 0 ], seg[ 1 ] ) );
            if ( it == given_segments.end() ) continue;
            auto [ u, v ] = editing::edge_vertices( k );
            if ( !on_meshed( u, v ) ) continue;
            const index_t a = std::min( seg[ 0 ], seg[ 1 ] ), b = std::max( seg[ 0 ], seg[ 1 ] );
            double pu = position( u, a, b ), pv = position( v, a, b );
            if ( pv < pu )
            {
                std::swap( u, v );
                std::swap( pu, pv );
            }
            edges.emplace_back( it->second, pu, u, v );
        }
        std::sort( edges.begin(), edges.end() );
        for ( const auto& [ s, p, u, v ] : edges )
        {
            out.segment_edges.insert( out.segment_edges.end(), { u, v } );
            out.segment_edge_sources.push_back( s );
        }
    }

    result<void> check_output( const tet_mesh& out, const surface_mesh_view& input, unsigned threads,
                               bool allow_uncovered, const char* who )
    {
        const mesh_validation_report check = validate_mesh( out, input, threads );
        if ( check.is_valid() &&
             ( allow_uncovered || ( check.uncovered_facets == 0 && check.uncovered_segments == 0 ) ) )
            return {};
        error e{ error_code::internal_error,
                 std::string( who ) + ": output validation failed",
                 failure_stage::output_validation,
                 {} };
        if ( !check.is_valid() )
        {
            e.message +=
                " (" + std::to_string( check.issue_count ) + " issue(s); first: " + check.issues.front().detail + ")";
            for ( const auto& is : check.issues ) e.elements.push_back( is.element );
        }
        else
        {
            e.message += " (" + std::to_string( check.uncovered_facets ) +
                         " input triangle(s) missing from the boundary, " + std::to_string( check.uncovered_segments ) +
                         " input segment(s) missing from the edges)";
        }
        return e;
    }
} // namespace tetramesh::detail
