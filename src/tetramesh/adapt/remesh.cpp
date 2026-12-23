#include "tetramesh/adapt/remesh.hpp"

#include <tetramesh/sizing.hpp>

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/internal_options.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/surface/coplanar.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh::remesh
{
    using delaunay::triangulation;

    error invalid( const std::string& who, std::string what )
    {
        return error{ error_code::invalid_input, who + ": " + std::move( what ), failure_stage::input_validation, {} };
    }

    namespace
    {
        class domain_builder
        {
        public:
            domain_builder( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads,
                            const std::string& who )
                : m_mesh( mesh ), m_input( input ), m_threads( threads ), m_who( who )
            {
            }

            result<domain_state> run()
            {
                if ( auto r = check_mesh(); !r ) return r.error();
                if ( auto r = build_triangulation(); !r ) return r.error();
                find_facets();
                find_constraint_faces();
                find_constraint_edges();
                m_out.meshed.assign( m_mesh.tetrahedron_regions.size(), 1 );
                m_out.region = m_mesh.tetrahedron_regions;
                m_out.mesh().ensure_slots();
                return std::move( m_out );
            }

        private:
            result<void> check_mesh();
            result<geometry::point_store> points() const;
            // Tetrahedron t of the mesh becomes slot t.
            result<void> build_triangulation();
            void find_facets();
            void find_constraint_faces();
            // The edges on input segments; those inside a coplanar group are no
            // constraints.
            void find_constraint_edges();
            std::unordered_set<std::uint64_t> constraint_segments();
            // The input segment an edge of a boundary triangle lies on.
            std::optional<editing::input_segment> segment_of( index_t u, index_t v ) const;

            const tet_mesh& m_mesh;
            const surface_mesh_view& m_input;
            unsigned m_threads;
            const std::string& m_who;
            domain_state m_out;
        };

        result<void> domain_builder::check_mesh()
        {
            const mesh_validation_report report = validate_mesh( m_mesh, m_input, m_threads );
            if ( !report.is_valid() )
                return invalid( m_who,
                                "the mesh does not validate against the input (" + report.issues.front().detail + ")" );
            if ( m_mesh.input_vertex_count != m_input.coordinates.size() / 3 )
                return invalid( m_who, "the mesh was made from another input" );
            m_out.uncovered = report.uncovered_facets != 0 || report.uncovered_segments != 0;
            return {};
        }

        result<geometry::point_store> domain_builder::points() const
        {
            geometry::point_store store( geometry::to_points( m_input.coordinates ) );
            const std::size_t n = m_mesh.input_vertex_count;
            for ( std::size_t v = n; v < n + m_mesh.steiner_points.size(); ++v )
            {
                const steiner_point& p = m_mesh.steiner_points[ v - n ];
                index_t id = invalid_index;
                switch ( p.kind )
                {
                case steiner_kind::segment:
                    if ( p.a < n && p.b < n ) id = store.add_implicit( p.a, p.b, p.t );
                    break;
                case steiner_kind::facet:
                    if ( p.a < n && p.b < n && p.c < n ) id = store.add_facet_point( p.a, p.b, p.c, p.t, p.s );
                    break;
                case steiner_kind::interior:
                    id = store.add_explicit( geometry::point_at( m_mesh.coordinates, v ) );
                    break;
                }
                if ( id != v )
                    return invalid( m_who, "Steiner point " + std::to_string( v ) + " cannot be represented" );
            }
            return store;
        }

        result<void> domain_builder::build_triangulation()
        {
            auto store = points();
            if ( !store ) return store.error();
            std::vector<editing::tetrahedron_vertices> tets( m_mesh.tetrahedra.size() / 4 );
            for ( std::size_t t = 0; t < tets.size(); ++t )
                std::copy_n( m_mesh.tetrahedra.begin() + static_cast<std::ptrdiff_t>( 4 * t ), 4, tets[ t ].begin() );
            auto built = triangulation::from_tetrahedra( std::move( *store ), tets );
            if ( !built )
            {
                error e = built.error();
                e.message = m_who + ": " + e.message;
                return e;
            }
            m_out.tr.emplace( std::move( *built ) );
            const auto check = delaunay::check_triangulation( *m_out.tr, delaunay::check_level::domain, m_threads );
            if ( !check.ok )
                return invalid( m_who, "the tetrahedra do not form a valid domain (" + check.message + ")" );
            return {};
        }

        void domain_builder::find_facets()
        {
            m_out.merged = !m_mesh.surface_triangles.empty();
            if ( !m_out.merged )
            {
                m_out.triangles = m_input.triangles;
                m_out.facet_ids.assign( m_input.surface_ids.begin(), m_input.surface_ids.end() );
                return;
            }
            m_out.triangles = m_mesh.surface_triangles;
            std::unordered_map<index_t, index_t> first; // group -> its first triangle
            for ( const index_t group : m_mesh.surface_triangle_groups )
            {
                const auto t = static_cast<index_t>( m_out.triangle_facets.size() );
                m_out.triangle_facets.push_back( first.emplace( group, t ).first->second );
            }
            if ( m_input.surface_ids.empty() ) return;
            std::unordered_map<index_t, std::int32_t> group_id;
            for ( std::size_t t = 0; t < m_mesh.input_triangle_groups.size(); ++t )
                group_id[ m_mesh.input_triangle_groups[ t ] ] = m_input.surface_ids[ t ];
            for ( const index_t group : m_mesh.surface_triangle_groups ) m_out.facet_ids.push_back( group_id[ group ] );
        }

        void domain_builder::find_constraint_faces()
        {
            for ( std::size_t b = 0; b < m_mesh.boundary_triangle_sources.size(); ++b )
                m_out.constraint_faces[ support::sorted(
                    { m_mesh.boundary_triangles[ 3 * b ], m_mesh.boundary_triangles[ 3 * b + 1 ],
                      m_mesh.boundary_triangles[ 3 * b + 2 ] } ) ] = m_mesh.boundary_triangle_sources[ b ];
        }

        std::unordered_set<std::uint64_t> domain_builder::constraint_segments()
        {
            std::unordered_set<std::uint64_t> inner;
            if ( m_out.merged ) inner = tetramesh::surface::inner_edges( m_out.triangles, m_out.triangle_facets );
            std::unordered_set<std::uint64_t> segments;
            for ( std::size_t t = 0; t < m_out.triangles.size() / 3; ++t )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const auto key =
                        editing::edge_key( m_out.triangles[ 3 * t + k ], m_out.triangles[ 3 * t + ( k + 1 ) % 3 ] );
                    if ( !inner.count( key ) ) segments.insert( key );
                }
            for ( std::size_t s = 0; 2 * s + 1 < m_input.segments.size(); ++s )
            {
                const index_t a = m_input.segments[ 2 * s ], b = m_input.segments[ 2 * s + 1 ];
                const auto key = editing::edge_key( a, b );
                segments.insert( key );
                if ( m_out.given_segments.emplace( key, static_cast<index_t>( s ) ).second )
                    m_out.segment_list.insert( m_out.segment_list.end(), { a, b } );
            }
            return segments;
        }

        std::optional<editing::input_segment> domain_builder::segment_of( index_t u, index_t v ) const
        {
            const geometry::point_store& store = m_out.tr->store();
            // A point inside a segment tells which one it is.
            editing::input_segment segment{ std::min( u, v ), std::max( u, v ) };
            for ( const index_t x : { v, u } )
            {
                if ( x < m_mesh.input_vertex_count ) continue;
                if ( store.kind( x ) != geometry::point_kind::segment ) return std::nullopt;
                const auto& q = store.segment_point( x );
                segment = { std::min( q.a, q.b ), std::max( q.a, q.b ) };
            }
            for ( const index_t x : { u, v } )
                if ( std::isnan( editing::segment_parameter( store, x, segment ) ) ) return std::nullopt;
            return segment;
        }

        void domain_builder::find_constraint_edges()
        {
            const std::unordered_set<std::uint64_t> segments = constraint_segments();
            for ( std::size_t b = 0; b < m_mesh.boundary_triangle_sources.size(); ++b )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const index_t u = m_mesh.boundary_triangles[ 3 * b + k ],
                                  v = m_mesh.boundary_triangles[ 3 * b + ( k + 1 ) % 3 ];
                    const auto s = segment_of( u, v );
                    if ( s && segments.count( editing::edge_key( ( *s )[ 0 ], ( *s )[ 1 ] ) ) )
                        m_out.constraint_edges[ editing::edge_key( u, v ) ] = *s;
                }
            for ( std::size_t e = 0; e < m_mesh.segment_edge_sources.size(); ++e )
            {
                const index_t s = m_mesh.segment_edge_sources[ e ];
                const index_t a = m_input.segments[ 2 * s ], b = m_input.segments[ 2 * s + 1 ];
                m_out.constraint_edges[ editing::edge_key( m_mesh.segment_edges[ 2 * e ],
                                                           m_mesh.segment_edges[ 2 * e + 1 ] ) ] = { std::min( a, b ),
                                                                                                     std::max( a, b ) };
            }
        }

        std::vector<index_t> parents_of( const tet_mesh& mesh, const tet_locator& locator )
        {
            std::vector<index_t> parents( mesh.tetrahedra.size() / 4 );
            for ( std::size_t t = 0; t < parents.size(); ++t )
            {
                std::array<double, 3> c{ 0, 0, 0 };
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t k = 0; k < 3; ++k )
                        c[ k ] += 0.25 * mesh.coordinates[ 3 * std::size_t{ mesh.tetrahedra[ 4 * t + i ] } + k ];
                parents[ t ] = locator.locate( c );
            }
            return parents;
        }
    } // namespace

    result<domain_state> rebuild( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads,
                                  const std::string& who )
    {
        return domain_builder( mesh, input, threads, who ).run();
    }

    size_field with_element_sizes( const size_field& field, std::span<const double> element_sizes,
                                   const std::shared_ptr<tet_locator>& locator )
    {
        size_field size = field;
        if ( element_sizes.empty() ) return size;
        const std::vector<double> sizes( element_sizes.begin(), element_sizes.end() );
        size.function =
            [ user = field.function, locator, sizes ]( const std::array<double, 3>& p, std::int32_t region_id )
        {
            double h = std::numeric_limits<double>::infinity();
            if ( user )
            {
                const double u = user( p, region_id );
                if ( u > 0 && std::isfinite( u ) ) h = u;
            }
            const index_t t = locator->locate( p );
            if ( t != invalid_index )
            {
                const double e = sizes[ t ];
                if ( e > 0 && std::isfinite( e ) ) h = std::min( h, e );
            }
            return h;
        };
        return size;
    }

    result<improvement> improve( domain_state& ds, const std::optional<optimize::optimize_options>& optimize,
                                 const std::optional<optimize::optimize_options>& repair )
    {
        editing::working_mesh mesh = ds.mesh();
        improvement out;
        if ( optimize )
        {
            auto r = optimize::optimize( mesh, *optimize );
            if ( !r ) return r.error();
            out.optimization = *r;
        }
        if ( repair )
        {
            const auto r = optimize::optimize( mesh, *repair );
            if ( !r ) return r.error();
            out.inverted_before_repair = r->inverted_before;
            out.repair_points = r->repair_insertions;
        }
        return out;
    }

    result<improvement> improve( domain_state& ds, const optimization_options& optimization,
                                 double max_radius_edge_ratio, const editing::target_measure& target, unsigned threads,
                                 bool repair_rounding )
    {
        std::optional<optimize::optimize_options> optimize, repair;
        if ( optimization.enabled )
            optimize = detail::optimizer_options( optimization, max_radius_edge_ratio, target, threads );
        if ( repair_rounding ) repair = detail::repair_options( optimization, max_radius_edge_ratio, target, threads );
        return improve( ds, optimize, repair );
    }

    void add( coarsening_statistics& total, const coarsening_statistics& pass )
    {
        total.passes += pass.passes;
        total.short_edges += pass.short_edges;
        total.removed_interior += pass.removed_interior;
        total.removed_facet += pass.removed_facet;
        total.removed_segment += pass.removed_segment;
        total.rejected_boundary += pass.rejected_boundary;
        total.rejected_quality += pass.rejected_quality;
        total.rejected_invalid += pass.rejected_invalid;
        total.parallel_rounds += pass.parallel_rounds;
    }

    result<adapt_result<generate_statistics>> finish( domain_state& ds, const tet_mesh& mesh,
                                                      const surface_mesh_view& input, const tet_locator& locator,
                                                      unsigned threads, const std::string& who,
                                                      const improvement& improved )
    {
        const auto output_error = [ & ]( const std::string& what )
        {
            return error{ error_code::internal_error, who + ": " + what, failure_stage::output_validation, {} };
        };
        if ( const auto check = delaunay::check_triangulation( *ds.tr, delaunay::check_level::domain, threads );
             !check.ok )
            return output_error( "tetrahedralization invalid: " + check.message );
        auto built = detail::build_tet_mesh(
            *ds.tr, input.coordinates,
            [ m = ds.mesh() ]( index_t t )
            {
                return m.space( t );
            },
            ds.constraint_faces, ds.facet_ids, /*interior_faces=*/true );
        if ( !built ) return output_error( built.error().message );
        tet_mesh& out = built->mesh;
        detail::store_segment_edges( out, ds.constraint_edges, ds.given_segments,
                                     []( index_t, index_t )
                                     {
                                         return true;
                                     } );
        if ( ds.merged )
        {
            out.surface_triangles = mesh.surface_triangles;
            out.surface_triangle_groups = mesh.surface_triangle_groups;
            out.input_triangle_groups = mesh.input_triangle_groups;
        }
        detail::store_optimization_results( built->statistics, improved.optimization, improved.inverted_before_repair,
                                            improved.repair_points );
        std::vector<index_t> parents = parents_of( out, locator );
        // Free the memory before the check of the output.
        const bool uncovered = ds.uncovered;
        ds = domain_state{};
        if ( auto r = detail::check_output( out, input, threads, uncovered, who.c_str() ); !r ) return r.error();
        return adapt_result<generate_statistics>{ std::move( out ), std::move( parents ),
                                                  std::move( built->statistics ) };
    }
} // namespace tetramesh::remesh
