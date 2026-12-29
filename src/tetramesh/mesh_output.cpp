#include "tetramesh/mesh_output.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/mesh_validation.hpp>

#include <string>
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
            mesh_builder( const editing::constrained_mesh& mesh, generate_statistics& statistics )
                : m_mesh( mesh ), m_tr( mesh.tr() ), m_statistics( statistics )
            {
            }

            [[nodiscard]] result<tet_mesh> run( meshed_surface surface )
            {
                add_vertices( surface.input().coordinates );
                add_tetrahedra();
                if ( auto r = add_faces( surface.surface_ids() ); !r ) return std::unexpected( r.error() );
                surface.store( m_out, m_mesh.edges() );
                store_sizes();
                return std::move( m_out );
            }

        private:
            void add_vertices( std::span<const double> input_coordinates );
            void add_tetrahedra();
            // The faces on the outside, between regions, and on input triangles.
            [[nodiscard]] result<void> add_faces( std::span<const std::int32_t> facet_ids );
            void store_sizes();

            const editing::constrained_mesh& m_mesh;
            const delaunay::triangulation& m_tr;
            std::vector<index_t> m_output_id; // per tetrahedron slot
            generate_statistics& m_statistics;
            tet_mesh m_out;
        };

        void mesh_builder::add_vertices( std::span<const double> input_coordinates )
        {
            const geometry::point_store& store = m_tr.store();
            tet_mesh& out = m_out;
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
            tet_mesh& out = m_out;
            m_output_id.assign( m_tr.slot_count(), invalid_index );
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                if ( !m_tr.alive( t ) || m_tr.is_ghost( t ) ) continue;
                m_output_id[ t ] = static_cast<index_t>( out.tetrahedron_regions.size() );
                out.tetrahedron_regions.push_back( m_mesh.region_of( t ) );
                const auto& v = m_tr.tet( t ).v;
                out.tetrahedra.insert( out.tetrahedra.end(), v.begin(), v.end() );
                if ( geometry::orient3d( store.approx( v[ 0 ] ), store.approx( v[ 1 ] ), store.approx( v[ 2 ] ),
                                         store.approx( v[ 3 ] ) ) != geometry::sign::positive )
                    ++m_statistics.rounding.inverted_after;
            }
        }

        result<void> mesh_builder::add_faces( std::span<const std::int32_t> facet_ids )
        {
            tet_mesh& out = m_out;
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                const index_t id = m_output_id[ t ];
                if ( id == invalid_index ) continue;
                const auto& tet = m_tr.tet( t );
                const bool may_have_constraint = m_tr.store().count_possibly_constrained( tet.v ) >= 3;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t neighbor = m_output_id[ tet.neighbor( i ) ];
                    out.neighbors.push_back( neighbor );
                    const bool interior = neighbor != invalid_index &&
                                          out.tetrahedron_regions[ neighbor ] == out.tetrahedron_regions[ id ];
                    if ( interior && !may_have_constraint ) continue;
                    const support::triple f = support::inward_face( tet.v, i );
                    const auto facet = m_mesh.faces().find( support::sorted( f ) );
                    if ( facet == m_mesh.faces().end() )
                    {
                        if ( interior ) continue;
                        return std::unexpected( error{ error_code::internal_error,
                                                       "a tetrahedron borders the outside across a non-input face" } );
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

        void mesh_builder::store_sizes()
        {
            m_statistics.input_vertices = m_out.input_vertex_count;
            m_statistics.steiner_points = m_out.steiner_points.size();
            m_statistics.tetrahedra = m_out.tetrahedron_regions.size();
            m_statistics.regions =
                std::unordered_set<std::int32_t>( m_out.tetrahedron_regions.begin(), m_out.tetrahedron_regions.end() )
                    .size();
        }
    } // namespace

    result<tet_mesh> build_tet_mesh( const editing::constrained_mesh& mesh, meshed_surface surface,
                                     generate_statistics& statistics )
    {
        return mesh_builder( mesh, statistics ).run( std::move( surface ) );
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
        return std::unexpected( std::move( e ) );
    }
} // namespace tetramesh::detail
