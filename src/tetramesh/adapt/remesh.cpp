#include "tetramesh/adapt/remesh.hpp"
#include "tetramesh/option_checks.hpp"

#include <tetramesh/sizing.hpp>

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/mesh_output.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/surface/find_planes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh::remesh
{
    using delaunay::triangulation;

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

            [[nodiscard]] result<domain_state> run()
            {
                if ( auto r = check_mesh(); !r ) return std::unexpected( r.error() );
                auto tr = build_triangulation();
                if ( !tr ) return std::unexpected( tr.error() );
                detail::meshed_surface surface( m_input, m_mesh );
                editing::edge_map edges = constraint_edges( tr->store(), surface );
                return domain_state{
                    { std::move( *tr ), constraint_faces(), std::move( edges ), m_mesh.tetrahedron_regions },
                    std::move( surface ),
                    m_uncovered };
            }

        private:
            [[nodiscard]] result<void> check_mesh();
            [[nodiscard]] result<geometry::point_store> points() const;
            // Tetrahedron t of the mesh becomes slot t.
            [[nodiscard]] result<triangulation> build_triangulation() const;
            [[nodiscard]] editing::face_map constraint_faces() const;
            // The edges on input segments; those inside a coplanar group are no
            // constraints.
            [[nodiscard]] editing::edge_map constraint_edges( const geometry::point_store& store,
                                                              const detail::meshed_surface& surface ) const;
            // The input segment an edge of a boundary triangle lies on.
            [[nodiscard]] std::optional<editing::input_segment> segment_of( const geometry::point_store& store,
                                                                            index_t u, index_t v ) const;

            const tet_mesh& m_mesh;
            const surface_mesh_view& m_input;
            unsigned m_threads;
            const std::string& m_who;
            bool m_uncovered = false;
        };

        result<void> domain_builder::check_mesh()
        {
            const mesh_validation_report report = validate_mesh( m_mesh, m_input, m_threads );
            if ( !report.is_valid() )
                return detail::invalid_input( m_who, "the mesh does not validate against the input (" +
                                                         report.issues.front().detail + ")" );
            if ( m_mesh.input_vertex_count != m_input.coordinates.size() / 3 )
                return detail::invalid_input( m_who, "the mesh was made from another input" );
            m_uncovered = report.uncovered_facets != 0 || report.uncovered_segments != 0;
            return {};
        }

        result<geometry::point_store> domain_builder::points() const
        {
            geometry::point_store store = tetramesh::surface::points_with_planes( m_input, m_mesh.coplanar_tolerance );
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
                    return detail::invalid_input( m_who,
                                                  "Steiner point " + std::to_string( v ) + " cannot be represented" );
            }
            return store;
        }

        result<triangulation> domain_builder::build_triangulation() const
        {
            auto store = points();
            if ( !store ) return std::unexpected( store.error() );
            std::vector<editing::tetrahedron_vertices> tets( m_mesh.tetrahedra.size() / 4 );
            for ( std::size_t t = 0; t < tets.size(); ++t )
                std::copy_n( m_mesh.tetrahedra.begin() + static_cast<std::ptrdiff_t>( 4 * t ), 4, tets[ t ].begin() );
            auto built = triangulation::from_tetrahedra( std::move( *store ), tets );
            if ( !built )
            {
                error e = built.error();
                e.message = m_who + ": " + e.message;
                return std::unexpected( std::move( e ) );
            }
            const auto check = delaunay::check_triangulation( *built, delaunay::check_level::domain, m_threads );
            if ( !check.ok )
                return detail::invalid_input( m_who,
                                              "the tetrahedra do not form a valid domain (" + check.message + ")" );
            return built;
        }

        editing::face_map domain_builder::constraint_faces() const
        {
            editing::face_map faces;
            for ( std::size_t b = 0; b < m_mesh.boundary_triangle_sources.size(); ++b )
                faces[ support::sorted( { m_mesh.boundary_triangles[ 3 * b ], m_mesh.boundary_triangles[ 3 * b + 1 ],
                                          m_mesh.boundary_triangles[ 3 * b + 2 ] } ) ] =
                    m_mesh.boundary_triangle_sources[ b ];
            return faces;
        }

        std::optional<editing::input_segment> domain_builder::segment_of( const geometry::point_store& store, index_t u,
                                                                          index_t v ) const
        {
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

        editing::edge_map domain_builder::constraint_edges( const geometry::point_store& store,
                                                            const detail::meshed_surface& surface ) const
        {
            editing::edge_map edges;
            std::unordered_set<std::uint64_t> segments;
            for ( const constrained::segment& s : surface.constraint_segments() )
                segments.insert( editing::edge_key( s.a, s.b ) );
            for ( std::size_t b = 0; b < m_mesh.boundary_triangle_sources.size(); ++b )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const index_t u = m_mesh.boundary_triangles[ 3 * b + k ],
                                  v = m_mesh.boundary_triangles[ 3 * b + ( k + 1 ) % 3 ];
                    const auto s = segment_of( store, u, v );
                    if ( s && segments.count( editing::edge_key( ( *s )[ 0 ], ( *s )[ 1 ] ) ) )
                        edges[ editing::edge_key( u, v ) ] = *s;
                }
            for ( std::size_t e = 0; e < m_mesh.segment_edge_sources.size(); ++e )
            {
                const index_t s = m_mesh.segment_edge_sources[ e ];
                const index_t a = m_input.segments[ 2 * s ], b = m_input.segments[ 2 * s + 1 ];
                edges[ editing::edge_key( m_mesh.segment_edges[ 2 * e ], m_mesh.segment_edges[ 2 * e + 1 ] ) ] = {
                    std::min( a, b ), std::max( a, b ) };
            }
            return edges;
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

        [[nodiscard]] result<generate_result> build_output( domain_state ds, unsigned threads )
        {
            if ( const auto check =
                     delaunay::check_triangulation( ds.mesh.tr(), delaunay::check_level::domain, threads );
                 !check.ok )
                return std::unexpected( error{ error_code::internal_error,
                                               "tetrahedralization invalid: " + check.message,
                                               failure_stage::output_validation,
                                               {} } );
            return detail::build_tet_mesh( ds.mesh, std::move( ds.surface ), /*interior_faces=*/true );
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

    support::run_monitor::stages stages( progress_stage stage, const optimization_options& optimization )
    {
        return { { progress_stage::input_validation, 0.1 },
                 { stage, 0.6 },
                 { progress_stage::optimization, optimization.enabled ? 0.15 : 0.0 },
                 { progress_stage::output, 0.15 } };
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

    result<adapt_result<generate_statistics>> finish( domain_state ds, const tet_locator& locator, unsigned threads,
                                                      const std::string& who, const detail::improvement& improved )
    {
        const surface_mesh_view input = ds.surface.input();
        const bool uncovered = ds.uncovered;
        // Frees the memory of ds before the check of the output.
        auto built = build_output( std::move( ds ), threads );
        if ( !built )
            return std::unexpected( error{ error_code::internal_error,
                                           who + ": " + built.error().message,
                                           failure_stage::output_validation,
                                           {} } );
        detail::store_optimization_results( built->statistics, improved );
        std::vector<index_t> parents = parents_of( built->mesh, locator );
        if ( auto r = detail::check_output( built->mesh, input, threads, uncovered, who.c_str() ); !r )
            return std::unexpected( r.error() );
        return adapt_result<generate_statistics>{ std::move( built->mesh ), std::move( parents ),
                                                  std::move( built->statistics ) };
    }
} // namespace tetramesh::remesh
