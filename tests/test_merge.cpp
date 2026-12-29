#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>

#include <gtest/gtest.h>

#include <set>

namespace tetramesh
{
    namespace
    {
        generate_options merged( bool refine )
        {
            generate_options o;
            o.merge_coplanar_facets = true;
            if ( refine ) o.refinement.emplace();
            if ( refine ) o.optimization.emplace();
            return o;
        }

        TEST( Merge, CanBeTurnedOff )
        {
            const auto m = test::star_prism_mesh();
            EXPECT_FALSE( generate( m.view() ).value().mesh.surface_triangles.empty() );
            generate_options o;
            o.merge_coplanar_facets = false;
            const auto r = generate( m.view(), o ).value();
            EXPECT_TRUE( r.mesh.surface_triangles.empty() );
            EXPECT_TRUE( r.mesh.surface_triangle_groups.empty() );
            EXPECT_TRUE( r.mesh.input_triangle_groups.empty() );
        }

        TEST( Merge, StarPrismCapsNoLongerForceSmallAngles )
        {
            const auto m = test::star_prism_mesh();
            auto r = generate( m.view(), merged( true ) );
            ASSERT_TRUE( r ) << r.error().message;
            const auto& mesh = r.value().mesh;
            EXPECT_TRUE( validate_mesh( mesh, m.view() ).is_valid() );
            // 10 sides and two caps.
            EXPECT_EQ( std::set<index_t>( mesh.input_triangle_groups.begin(), mesh.input_triangle_groups.end() ).size(),
                       12u );
            EXPECT_EQ( mesh.surface_triangles.size(), m.tris.size() );
            EXPECT_NE( mesh.surface_triangles, m.tris ); // the caps were flipped
            for ( index_t s : mesh.boundary_triangle_sources ) EXPECT_LT( s, mesh.surface_triangles.size() / 3 );
            const auto q = analyze( mesh );
            EXPECT_GT( q.min_dihedral_deg.min, 15.0 );
            const auto unmerged = generate( m.view(),
                                            []
                                            {
                                                auto o = merged( true );
                                                o.merge_coplanar_facets = false;
                                                return o;
                                            }() )
                                      .value();
            EXPECT_LT( r.value().statistics.tetrahedra, unmerged.statistics.tetrahedra );
        }

        TEST( Merge, DifferentSurfaceIdsAreNotMerged )
        {
            const auto m = test::box_mesh();
            std::vector<std::int32_t> ids( m.tris.size() / 3 );
            for ( std::size_t t = 0; t < ids.size(); ++t ) ids[ t ] = static_cast<std::int32_t>( t );
            const surface_mesh_view v{ m.coords, m.tris, ids };
            auto r = generate( v, merged( false ) );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( std::set<index_t>( r.value().mesh.input_triangle_groups.begin(),
                                          r.value().mesh.input_triangle_groups.end() )
                           .size(),
                       ids.size() );
            EXPECT_EQ( r.value().mesh.surface_triangles, m.tris );
            EXPECT_TRUE( validate_mesh( r.value().mesh, v ).is_valid() );
            // One group per face.
            const std::vector<std::int32_t> same( ids.size(), 7 );
            const surface_mesh_view w{ m.coords, m.tris, same };
            const auto s = generate( w, merged( false ) ).value();
            EXPECT_EQ(
                std::set<index_t>( s.mesh.input_triangle_groups.begin(), s.mesh.input_triangle_groups.end() ).size(),
                6u );
            for ( std::int32_t id : s.mesh.boundary_triangle_surface_ids ) EXPECT_EQ( id, 7 );
        }

        TEST( Merge, GroupsAreFacetsWithoutInnerEdges )
        {
            // The edges inside a group are no constraints: no acute corner, and all
            // targets are met.
            const auto m = test::cylinder_mesh( 48, 1.0, 2.0 );
            generate_options o;
            o.merge_coplanar_facets = true;
            o.refinement.emplace();
            o.refinement->max_radius_edge_ratio = 2.0;
            o.refinement->size.global_size = 0.15;
            const auto r = generate( m.view(), o );
            ASSERT_TRUE( r );
            const tet_mesh& mesh = r.value().mesh;
            EXPECT_TRUE( mesh.diagnostics.protected_vertices.empty() );
            EXPECT_TRUE( mesh.diagnostics.protected_segments.empty() );
            const auto unmet = report_unmet( mesh, o, r.value().statistics.refinement );
            EXPECT_EQ( unmet.radius_edge_violations, 0u );
            EXPECT_EQ( unmet.size_violations, 0u );
            // The source is the first triangle of the group.
            std::vector<index_t> first( mesh.surface_triangle_groups.size(), invalid_index );
            for ( std::size_t t = mesh.surface_triangle_groups.size(); t-- > 0; )
                first[ mesh.surface_triangle_groups[ t ] ] = static_cast<index_t>( t );
            for ( index_t s : mesh.boundary_triangle_sources )
                EXPECT_EQ( first[ mesh.surface_triangle_groups[ s ] ], s );
            ASSERT_TRUE( validate_mesh( mesh, m.view() ).is_valid() );
            auto bad = mesh;
            for ( index_t& s : bad.boundary_triangle_sources )
            {
                bool moved = false;
                for ( std::size_t t = 0; t < mesh.surface_triangle_groups.size() && !moved; ++t )
                {
                    if ( t == s || mesh.surface_triangle_groups[ t ] != mesh.surface_triangle_groups[ s ] ) continue;
                    s = static_cast<index_t>( t );
                    moved = true;
                }
                if ( moved ) break;
            }
            const auto rep = validate_mesh( bad, m.view() );
            ASSERT_FALSE( rep.is_valid() );
            EXPECT_EQ( rep.issues.front().kind, mesh_issue_kind::wrong_boundary_triangle );
            // A triangle of a cap is missing.
            auto open = mesh;
            const std::size_t last = open.boundary_triangle_sources.size() - 1;
            open.boundary_triangles.resize( 3 * last );
            open.boundary_triangle_sources.pop_back();
            open.boundary_triangle_surface_ids.pop_back();
            open.boundary_triangle_tetrahedra.pop_back();
            EXPECT_FALSE( validate_mesh( open, m.view() ).is_valid() );
        }

        TEST( Merge, InnerEdgesFollowTheTetrahedralization )
        {
            // These shapes need no added point.
            for ( const auto& m :
                  { test::hollow_box_mesh(), test::cylinder_mesh( 48, 1.0, 2.0 ), test::star_prism_mesh() } )
            {
                const auto r = generate( m.view(), merged( false ) );
                ASSERT_TRUE( r );
                EXPECT_TRUE( r.value().mesh.steiner_points.empty() );
                EXPECT_EQ( r.value().statistics.recovery.missing_segments, 0u );
                EXPECT_TRUE( validate_mesh( r.value().mesh, m.view() ).is_valid() );
            }
        }

        TEST( Merge, ValidatorRejectsAWrongRetriangulation )
        {
            const auto m = test::star_prism_mesh();
            const tet_mesh good = generate( m.view(), merged( false ) ).value().mesh;
            ASSERT_TRUE( validate_mesh( good, m.view() ).is_valid() );
            auto expect_retriangulation_issue = [ & ]( const tet_mesh& bad )
            {
                const auto rep = validate_mesh( bad, m.view() );
                ASSERT_FALSE( rep.is_valid() );
                EXPECT_EQ( rep.issues.front().kind, mesh_issue_kind::surface_retriangulation );
            };
            { // reversed triangle
                auto bad = good;
                std::swap( bad.surface_triangles[ 0 ], bad.surface_triangles[ 1 ] );
                expect_retriangulation_issue( bad );
            }
            { // input groups relabelled
                auto bad = good;
                std::swap( bad.input_triangle_groups.front(), bad.input_triangle_groups.back() );
                expect_retriangulation_issue( bad );
            }
            { // a triangle moved to another group
                auto bad = good;
                bad.surface_triangle_groups[ 0 ] = bad.surface_triangle_groups[ 0 ] == 0 ? 1 : 0;
                expect_retriangulation_issue( bad );
            }
            { // another outline
                auto bad = good;
                const index_t g = bad.surface_triangle_groups[ 0 ];
                for ( std::size_t t = 1; t < bad.surface_triangle_groups.size(); ++t )
                {
                    if ( bad.surface_triangle_groups[ t ] != g ) continue;
                    bad.surface_triangles[ 0 ] = bad.surface_triangles[ 3 * t ];
                    bad.surface_triangles[ 1 ] = bad.surface_triangles[ 3 * t + 1 ];
                    bad.surface_triangles[ 2 ] = bad.surface_triangles[ 3 * t + 2 ];
                    break;
                }
                expect_retriangulation_issue( bad );
            }
        }
    } // namespace
} // namespace tetramesh
