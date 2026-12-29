#include "meshes.hpp"
#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/surface_improvement.hpp>
#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <set>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using geometry::point3d;
        using namespace test;

        point3d corner( const surface_mesh_view& s, std::size_t t, std::size_t i )
        {
            return geometry::point_at( s.coordinates, s.triangles[ 3 * t + i ] );
        }

        // For points spread over the triangles of `from`.
        bool is_within( double distance, const surface_mesh_view& from, const surface_mesh_view& to )
        {
            constexpr int parts = 6;
            std::size_t near = 0;
            for ( std::size_t t = 0; t < from.triangles.size() / 3; ++t )
                for ( int i = 0; i <= parts; ++i )
                    for ( int j = 0; i + j <= parts; ++j )
                    {
                        const point3d p =
                            geometry::scale( geometry::add( geometry::add( geometry::scale( corner( from, t, 0 ), i ),
                                                                           geometry::scale( corner( from, t, 1 ), j ) ),
                                                            geometry::scale( corner( from, t, 2 ), parts - i - j ) ),
                                             1.0 / parts );
                        const auto is_near = [ & ]( std::size_t u )
                        {
                            return geometry::triangle_distance2( p, corner( to, u, 0 ), corner( to, u, 1 ),
                                                                 corner( to, u, 2 ) ) <= distance * distance;
                        };
                        // Mostly the same as for the last point.
                        if ( is_near( near ) ) continue;
                        const std::size_t count = to.triangles.size() / 3;
                        near = 0;
                        while ( near < count && !is_near( near ) ) ++near;
                        if ( near == count ) return false;
                    }
            return true;
        }

        std::set<std::pair<index_t, index_t>> edges_of( std::span<const index_t> triangles )
        {
            std::set<std::pair<index_t, index_t>> edges;
            for ( std::size_t t = 0; t < triangles.size(); t += 3 )
                for ( std::size_t i = 0; i < 3; ++i )
                    edges.insert( std::minmax( triangles[ t + i ], triangles[ t + ( i + 1 ) % 3 ] ) );
            return edges;
        }

        // With the vertex numbers of the input.
        std::set<std::pair<index_t, index_t>> input_edges_of( const improve_surface_result& r )
        {
            std::vector<index_t> triangles = r.surface.triangles;
            for ( index_t& v : triangles ) v = r.vertex_sources[ v ];
            return edges_of( triangles );
        }

        std::size_t thin_triangles( const surface_mesh_view& s, double angle_deg )
        {
            const auto r = improve_surface( s, 1e-300, { angle_deg, 40 } );
            return r ? r->thin_triangles : s.triangles.size();
        }

        void expect_vertices_of_the_input( const surface_mesh_view& input, const improve_surface_result& r )
        {
            ASSERT_EQ( r.surface.coordinates.size(), 3 * r.vertex_sources.size() );
            for ( std::size_t v = 0; v < r.vertex_sources.size(); ++v )
                EXPECT_EQ( geometry::point_at( r.surface.coordinates, v ),
                           geometry::point_at( input.coordinates, r.vertex_sources[ v ] ) );
            ASSERT_EQ( r.surface.triangles.size(), 3 * r.triangle_sources.size() );
        }

        // A square in the plane z = 0 of n x n cells, much longer along y than along x.
        mesh stretched_grid( int n )
        {
            mesh m;
            for ( int i = 0; i <= n; ++i )
                for ( int j = 0; j <= n; ++j ) m.coords.insert( m.coords.end(), { 0.1 * i, 1.0 * j, 0.0 } );
            const auto at = [ n ]( int i, int j )
            {
                return static_cast<index_t>( i * ( n + 1 ) + j );
            };
            for ( int i = 0; i < n; ++i )
                for ( int j = 0; j < n; ++j )
                    m.tris.insert( m.tris.end(), { at( i, j ), at( i + 1, j ), at( i + 1, j + 1 ), at( i, j ),
                                                   at( i + 1, j + 1 ), at( i, j + 1 ) } );
            return m;
        }

        TEST( SurfaceImprovement, StaysWithinTheTolerance )
        {
            // Thin triangles at the poles.
            const mesh sphere = uv_sphere_mesh( 20, 40 );
            const std::size_t before = thin_triangles( sphere.view(), 25 );
            for ( const double tolerance : { 0.003, 0.02 } )
            {
                const auto r = improve_surface( sphere.view(), tolerance );
                ASSERT_TRUE( r ) << r.error().message;
                expect_vertices_of_the_input( sphere.view(), *r );
                const auto report = validate_surface( r->surface.view() );
                ASSERT_TRUE( report );
                EXPECT_TRUE( report->is_valid() );
                EXPECT_LT( r->thin_triangles, before );
                EXPECT_GT( r->deviation, 0 );
                EXPECT_LE( r->deviation, tolerance );
                EXPECT_TRUE( is_within( r->deviation * ( 1 + 1e-9 ), sphere.view(), r->surface.view() ) );
                EXPECT_TRUE( is_within( r->deviation * ( 1 + 1e-9 ), r->surface.view(), sphere.view() ) );
            }
        }

        TEST( SurfaceImprovement, GivesFewerFlatTetrahedra )
        {
            const mesh sphere = uv_sphere_mesh( 20, 40 );
            const auto r = improve_surface( sphere.view(), 0.02 );
            ASSERT_TRUE( r ) << r.error().message;
            generate_options options;
            options.refinement.emplace();
            options.optimization.emplace();
            options.refinement->size.global_size = 0.3;
            quality_targets targets;
            targets.min_dihedral_deg = 12;
            const auto flat = [ & ]( const surface_mesh_view& s )
            {
                const auto g = generate( s, options );
                EXPECT_TRUE( g ) << g.error().message;
                return g ? analyze( g->mesh, targets ).min_dihedral_violations : 0;
            };
            EXPECT_LT( flat( r->surface.view() ), flat( sphere.view() ) );
        }

        TEST( SurfaceImprovement, AnglesHardlyGetSmaller )
        {
            // Wherever a vertex is removed first, an angle gets smaller. Many are removed.
            const mesh grid = stretched_grid( 30 );
            const auto r = improve_surface( grid.view(), 1e-6 );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_LT( r->surface.triangles.size(), grid.tris.size() / 2 );
            const double angle = std::atan( 0.1 ) * 180 / std::numbers::pi;
            EXPECT_EQ( thin_triangles( r->surface.view(), 0.95 * angle ), 0u );
        }

        TEST( SurfaceImprovement, KeepsAGoodSurface )
        {
            const mesh box = box_mesh();
            const auto r = improve_surface( box.view(), 0.1 );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r->surface.coordinates, box.coords );
            EXPECT_EQ( r->surface.triangles, box.tris );
            EXPECT_EQ( r->deviation, 0 );
            EXPECT_EQ( r->thin_triangles, 0u );
        }

        TEST( SurfaceImprovement, KeepsSharpAndOpenEdges )
        {
            // The sides are thin triangles, between rims that are sharp.
            const mesh cylinder = cylinder_mesh( 12, 1, 20 );
            const auto r = improve_surface( cylinder.view(), 0.01, { 25, 20 } );
            ASSERT_TRUE( r ) << r.error().message;
            const auto before = edges_of( cylinder.tris ), after = input_edges_of( *r );
            for ( const auto& [ a, b ] : before )
            {
                const point3d p = geometry::point_at( cylinder.coords, a ),
                              q = geometry::point_at( cylinder.coords, b );
                const bool on_rim = p[ 2 ] == q[ 2 ] && std::fabs( std::hypot( p[ 0 ], p[ 1 ] ) - 1 ) < 1e-9 &&
                                    std::fabs( std::hypot( q[ 0 ], q[ 1 ] ) - 1 ) < 1e-9;
                EXPECT_TRUE( !on_rim || after.contains( { a, b } ) ) << a << ' ' << b;
            }

            const mesh grid = stretched_grid( 10 );
            const auto flat = improve_surface( grid.view(), 1e-6 );
            ASSERT_TRUE( flat ) << flat.error().message;
            EXPECT_LT( flat->surface.triangles.size(), grid.tris.size() );
            const auto kept = input_edges_of( *flat );
            for ( index_t i = 0; i < 10; ++i )
            {
                EXPECT_TRUE( kept.contains( { i, i + 1 } ) );
                EXPECT_TRUE( kept.contains( { 11 * i, 11 * ( i + 1 ) } ) );
            }
        }

        TEST( SurfaceImprovement, KeepsIdsAndSegments )
        {
            const mesh grid = stretched_grid( 10 );
            surface_mesh_view input = grid.view();
            std::vector<std::int32_t> ids( grid.tris.size() / 3 );
            for ( std::size_t t = 0; t < ids.size(); ++t ) ids[ t ] = t / 20 < 5 ? 3 : 4;
            input.surface_ids = ids;
            const std::vector<index_t> segments{ 22, 23, 23, 24 };
            input.segments = segments;
            const auto r = improve_surface( input, 1e-6 );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_LT( r->surface.triangles.size(), grid.tris.size() );
            ASSERT_EQ( r->surface.surface_ids.size(), r->triangle_sources.size() );
            double area = 0;
            for ( std::size_t t = 0; t < r->triangle_sources.size(); ++t )
            {
                EXPECT_EQ( r->surface.surface_ids[ t ], ids[ r->triangle_sources[ t ] ] );
                const point3d a = corner( r->surface.view(), t, 0 );
                const double twice =
                    geometry::length( geometry::cross( geometry::sub( corner( r->surface.view(), t, 1 ), a ),
                                                       geometry::sub( corner( r->surface.view(), t, 2 ), a ) ) );
                if ( r->surface.surface_ids[ t ] == 3 ) area += 0.5 * twice;
            }
            EXPECT_NEAR( area, 5.0, 1e-9 );
            ASSERT_EQ( r->surface.segments.size(), 4u );
            const auto edges = input_edges_of( *r );
            for ( std::size_t s = 0; s < 4; ++s )
                EXPECT_EQ( r->vertex_sources[ r->surface.segments[ s ] ], segments[ s ] );
            EXPECT_TRUE( edges.contains( { 22, 23 } ) );
            EXPECT_TRUE( edges.contains( { 23, 24 } ) );
        }

        TEST( SurfaceImprovement, DoesNotTouchNearSurfaces )
        {
            // The gap is much smaller than the tolerance.
            mesh spheres = uv_sphere_mesh( 20, 40 );
            const mesh inner = uv_sphere_mesh( 20, 40, 0.999 );
            const auto first = static_cast<index_t>( spheres.coords.size() / 3 );
            spheres.coords.insert( spheres.coords.end(), inner.coords.begin(), inner.coords.end() );
            for ( const index_t v : inner.tris ) spheres.tris.push_back( first + v );
            // A segment and a vertex just below the surface.
            spheres.coords.insert( spheres.coords.end(), { 0, 0, 0.9985, 0, 0, 0.9, 0.05, 0, 0.9975 } );
            const auto end = static_cast<index_t>( spheres.coords.size() / 3 );
            spheres.segs = { end - 3, end - 2 };
            validation_options any_surface;
            any_surface.plc = true;
            ASSERT_TRUE( validate_surface( spheres.view(), any_surface )->is_valid() );
            const auto r = improve_surface( spheres.view(), 0.05 );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_LT( r->surface.triangles.size(), spheres.tris.size() );
            const auto report = validate_surface( r->surface.view(), any_surface );
            ASSERT_TRUE( report );
            EXPECT_TRUE( report->is_valid() ) << to_error( *report ).message;
        }

        TEST( SurfaceImprovement, Errors )
        {
            const mesh box = box_mesh();
            const auto code = []( const auto& r )
            {
                return r ? error_code{} : r.error().code;
            };
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for ( const double tolerance : { 0.0, -1.0, nan } )
            {
                const auto r = improve_surface( box.view(), tolerance );
                ASSERT_FALSE( r );
                EXPECT_EQ( code( r ), error_code::invalid_input );
            }
            for ( const improve_surface_options& options :
                  { improve_surface_options{ 0, 40 }, improve_surface_options{ 61, 40 },
                    improve_surface_options{ 25, 0 }, improve_surface_options{ 25, 90 },
                    improve_surface_options{ nan, 40 } } )
                EXPECT_FALSE( improve_surface( box.view(), 0.1, options ) );
            mesh crossing = box;
            const mesh other = box_mesh( 0.5, 0.5, 0.5 );
            crossing.coords.insert( crossing.coords.end(), other.coords.begin(), other.coords.end() );
            for ( const index_t v : other.tris ) crossing.tris.push_back( v + 8 );
            const auto r = improve_surface( crossing.view(), 0.1 );
            ASSERT_FALSE( r );
            EXPECT_EQ( code( r ), error_code::invalid_input );
        }
    } // namespace
} // namespace tetramesh
