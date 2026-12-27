// Bodies that touch only along an edge or at a vertex, and the space between bodies, which
// must not affect the mesh.

#include "meshes.hpp"

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using delaunay::triangulation;
        using geometry::point3d;
        using tetrahedra = std::vector<std::array<index_t, 4>>;

        std::vector<index_t> tetrahedra_at( const triangulation& tr, std::span<const index_t> vertices )
        {
            std::vector<index_t> found;
            for ( index_t t = 0; t < tr.slot_count(); ++t )
                if ( tr.alive( t ) && std::all_of( vertices.begin(), vertices.end(),
                                                   [ & ]( index_t v )
                                                   {
                                                       return editing::has_vertex( tr.tet( t ).v, v );
                                                   } ) )
                    found.push_back( t );
            return found;
        }

        index_t finite_tetrahedron_at( const triangulation& tr, index_t v )
        {
            const auto found = tetrahedra_at( tr, std::array{ v } );
            return *std::ranges::find_if( found,
                                          [ & ]( index_t t )
                                          {
                                              return !tr.is_ghost( t );
                                          } );
        }

        void expect_domain( const triangulation& tr )
        {
            const auto check = delaunay::check_triangulation( tr, delaunay::check_level::domain );
            EXPECT_TRUE( check.ok ) << check.message;
        }

        // The ring has all of them, and passes through each gap from one body to the next.
        void expect_full_ring( triangulation& tr, index_t a, index_t b )
        {
            editing::face_map faces;
            editing::edge_map edges;
            std::vector<std::int32_t> region;
            const editing::working_mesh mesh{ tr, faces, edges, region };
            std::vector<index_t> ring;
            mesh.edge_star( a, b, ring );
            std::sort( ring.begin(), ring.end() );
            EXPECT_EQ( ring, tetrahedra_at( tr, std::array{ a, b } ) );
        }

        // Three tetrahedra around the edge 01, with a gap after each. The one at place k has the
        // vertices 2 + 2 order[ k ] and the next.
        triangulation three_around_an_edge( const std::array<index_t, 3>& order = { 0, 1, 2 } )
        {
            const std::array<std::array<point3d, 2>, 3> places{ { { { { 3, 0, 0 }, { 2, 2, 0 } } },
                                                                  { { { 0, 3, 0 }, { -2.5, 1.5, 0 } } },
                                                                  { { { -3, 0, 0 }, { 0.5, -3, 0 } } } } };
            std::vector<point3d> points{ { 0, 0, 0 }, { 0, 0, 1 }, {}, {}, {}, {}, {}, {} };
            tetrahedra tets;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const index_t v = 2 + 2 * order[ k ];
                points[ v ] = places[ k ][ 0 ];
                points[ v + 1 ] = places[ k ][ 1 ];
                tets.push_back( { 0, v, v + 1, 1 } );
            }
            return triangulation::from_tetrahedra( geometry::point_store( points ), tets ).value();
        }

        TEST( TouchingBodies, GapsAroundAnEdgeAreNotMixedUp )
        {
            std::array<index_t, 3> order{ 0, 1, 2 };
            do
            {
                triangulation tr = three_around_an_edge( order );
                expect_domain( tr );
                expect_full_ring( tr, 0, 1 );
                // The two sides of each gap.
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const index_t from = 3 + 2 * order[ k ], to = 2 + 2 * order[ ( k + 1 ) % 3 ];
                    for ( const index_t t : tetrahedra_at( tr, std::array<index_t, 3>{ 0, 1, from } ) )
                    {
                        if ( !tr.is_ghost( t ) ) continue;
                        const auto& tet = tr.tet( t );
                        const index_t across = tet.neighbor( support::place_of( tet.v, from ) );
                        EXPECT_TRUE( editing::has_vertex( tr.tet( across ).v, to ) );
                    }
                }
            } while ( std::ranges::next_permutation( order ).found );
        }

        TEST( TouchingBodies, APointOnTheSharedEdgeSplitsAllBodies )
        {
            triangulation tr = three_around_an_edge();
            // Each body is one tetrahedron at first, with all its faces on the boundary.
            const auto constraint = []( const std::array<index_t, 3>& )
            {
                return true;
            };
            for ( const double t : { 0.5, 0.25 } )
            {
                const index_t p = delaunay::point_editor( tr ).add_on_segment( { 0, 1 }, t );
                const auto cavity = tr.find_cavity( p, finite_tetrahedron_at( tr, 0 ), constraint );
                ASSERT_TRUE( cavity ) << cavity.error().message;
                ASSERT_TRUE( tr.commit_cavity( p, *cavity ) );
                expect_domain( tr );
                expect_full_ring( tr, 0, p );
            }
            EXPECT_EQ( tr.finite_tetrahedra().size(), 9u );
        }

        TEST( TouchingBodies, AVertexKnowsAllItsTetrahedra )
        {
            const std::vector<point3d> points{ { 0, 0, 0 },  { 1, 0, 0 },  { 0, 1, 0 }, { 0, 0, 1 },
                                               { -1, 0, 0 }, { 0, -1, 0 }, { 0, 0, -1 } };
            const tetrahedra tets{ { 0, 1, 2, 3 }, { 0, 5, 4, 6 } };
            triangulation tr = triangulation::from_tetrahedra( geometry::point_store( points ), tets ).value();
            const auto expect_star = [ & ]
            {
                std::vector<index_t> star;
                tr.star_with_ghosts( 0, star );
                std::sort( star.begin(), star.end() );
                EXPECT_EQ( star, tetrahedra_at( tr, std::array<index_t, 1>{ 0 } ) );
                EXPECT_TRUE( tr.has_edge( 0, 1 ) );
                EXPECT_TRUE( tr.has_edge( 0, 4 ) );
                EXPECT_TRUE( tr.has_face( 0, 1, 2 ) );
                EXPECT_TRUE( tr.has_face( 0, 4, 5 ) );
                EXPECT_FALSE( tr.has_edge( 1, 4 ) );
            };
            expect_star();
            const auto no_constraint = []( const std::array<index_t, 3>& )
            {
                return false;
            };
            for ( const double x : { 0.1, 0.05, -0.1, 0.02, -0.05, -0.02 } )
            {
                const index_t p = delaunay::point_editor( tr ).add_interior( { x, x, x } );
                const auto cavity = tr.find_cavity( p, finite_tetrahedron_at( tr, x > 0 ? 1 : 4 ), no_constraint );
                ASSERT_TRUE( cavity ) << cavity.error().message;
                ASSERT_TRUE( tr.commit_cavity( p, *cavity ) );
                expect_star();
            }
        }

        // Unit cubes at these places. Vertices are shared.
        test::mesh cubes( const std::vector<std::array<int, 3>>& places )
        {
            test::mesh m;
            std::map<std::array<int, 3>, index_t> vertex;
            for ( const auto& [ x, y, z ] : places )
            {
                std::array<index_t, 8> v{};
                for ( int i = 0; i < 8; ++i )
                {
                    const std::array<int, 3> at{ x + ( i & 1 ), y + ( i >> 1 & 1 ), z + ( i >> 2 & 1 ) };
                    const auto [ it, is_new ] = vertex.emplace( at, static_cast<index_t>( vertex.size() ) );
                    if ( is_new ) m.add_vertex( at[ 0 ], at[ 1 ], at[ 2 ] );
                    v[ static_cast<std::size_t>( i ) ] = it->second;
                }
                constexpr std::array<std::array<std::size_t, 4>, 6> sides{ { { 0, 2, 3, 1 },
                                                                             { 4, 5, 7, 6 },
                                                                             { 0, 1, 5, 4 },
                                                                             { 2, 6, 7, 3 },
                                                                             { 0, 4, 6, 2 },
                                                                             { 1, 3, 7, 5 } } };
                for ( const auto& s : sides )
                {
                    m.add_triangle( v[ s[ 0 ] ], v[ s[ 1 ] ], v[ s[ 2 ] ] );
                    m.add_triangle( v[ s[ 0 ] ], v[ s[ 2 ] ], v[ s[ 3 ] ] );
                }
            }
            return m;
        }

        TEST( TouchingBodies, AreMeshedAndRefined )
        {
            const std::vector<std::vector<std::array<int, 3>>> cases{
                { { 0, 0, 0 }, { 1, 1, 0 } },                           // at an edge
                { { 0, 0, 0 }, { 1, 1, 1 } },                           // at a vertex
                { { 0, 0, 0 }, { 1, 1, 0 }, { 1, 0, 1 }, { 0, 1, 1 } }, // at both, around a gap
            };
            for ( const auto& places : cases )
            {
                const test::mesh m = cubes( places );
                generate_options o;
                o.plc = true;
                o.refinement.enabled = true;
                o.refinement.size.global_size = 0.25;
                o.refinement.regions = 4;
                o.threads = 2;
                const auto g = generate( m.view(), o );
                ASSERT_TRUE( g ) << g.error().message;
                EXPECT_EQ( analyze_size( g->mesh, o.refinement.size ).oversized, 0u );
                const auto a = analyze( g->mesh, {} );
                EXPECT_NEAR( a.total_volume, static_cast<double>( places.size() ), 1e-9 );
                EXPECT_LE( a.radius_edge_ratio.max, 2.0 );

                adapt_options finer;
                finer.refinement.size.global_size = 0.15;
                const auto r = refine_mesh( g->mesh, m.view(), finer );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
                EXPECT_EQ( analyze_size( r->mesh, finer.refinement.size ).oversized, 0u );
            }
        }

        TEST( TouchingBodies, ANarrowGapTakesNoTetrahedra )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = 0.15;
            const auto count = [ & ]( const test::mesh& m )
            {
                const auto g = generate( m.view(), o );
                return g ? g->mesh.tetrahedra.size() / 4 : 0;
            };
            test::mesh both = test::box_mesh();
            both.append( test::box_mesh( 1.001, 0, 0 ) );
            const std::size_t one = count( test::box_mesh() );
            EXPECT_GT( one, 5000u );
            EXPECT_LT( 100 * count( both ), 110 * 2 * one );
        }
    } // namespace
} // namespace tetramesh
