// The result depends on the regions, but not on the threads.

#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/report.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        generate_options options( double h, std::size_t regions, unsigned threads, bool optimize = false )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.refinement.max_radius_edge_ratio = 2.0;
            o.refinement.regions = regions;
            o.optimization.enabled = optimize;
            o.optimization.regions = regions;
            o.merge_coplanar_facets = true;
            o.threads = threads;
            return o;
        }

        void expect_same_mesh( const generate_result& x, const generate_result& y )
        {
            const tet_mesh& a = x.mesh;
            const tet_mesh& b = y.mesh;
            EXPECT_EQ( a.coordinates, b.coordinates );
            EXPECT_EQ( a.tetrahedra, b.tetrahedra );
            EXPECT_EQ( a.neighbors, b.neighbors );
            EXPECT_EQ( a.boundary_triangles, b.boundary_triangles );
            EXPECT_EQ( a.steiner_points.size(), b.steiner_points.size() );
            EXPECT_EQ( x.statistics.refinement.round_insertions, y.statistics.refinement.round_insertions );
            EXPECT_EQ( x.statistics.refinement.round_boundary_points, y.statistics.refinement.round_boundary_points );
        }

        TEST( RefineRounds, DoNotDependOnTheThreadCount )
        {
            // The hollow box also has tetrahedra outside the mesh.
            const std::pair<test::mesh, double> cases[] = { { test::box_mesh(), 0.2 },
                                                            { test::hollow_box_mesh(), 0.35 } };
            for ( const auto& [ m, h ] : cases )
            {
                const auto ref = generate( m.view(), options( h, 4, 1, true ) );
                ASSERT_TRUE( ref );
                EXPECT_GT( ref.value().statistics.refinement.parallel_rounds, 0u );
                EXPECT_GT( ref.value().statistics.refinement.round_insertions, 0u );
                EXPECT_GT( ref.value().statistics.optimization.parallel_rounds, 0u );
                EXPECT_GT( ref.value().statistics.optimization.round_changes, 0u );
                for ( unsigned threads : { 2u, 3u } )
                {
                    const auto r = generate( m.view(), options( h, 4, threads, true ) );
                    ASSERT_TRUE( r );
                    expect_same_mesh( r.value(), ref.value() );
                }
            }
        }

        TEST( RefineRounds, MeetTheTargetsLikeTheSequentialRefinement )
        {
            const auto m = test::box_mesh();
            const auto seq = generate( m.view(), options( 0.2, 1, 2 ) );
            const auto par = generate( m.view(), options( 0.2, 8, 2 ) );
            ASSERT_TRUE( seq );
            ASSERT_TRUE( par );
            EXPECT_EQ( seq.value().statistics.refinement.parallel_rounds, 0u );
            EXPECT_GT( par.value().statistics.refinement.round_insertions, 0u );
            EXPECT_TRUE(
                report_unmet( seq.value().mesh, options( 0.2, 1, 2 ), seq.value().statistics.refinement ).all_met );
            EXPECT_TRUE(
                report_unmet( par.value().mesh, options( 0.2, 8, 2 ), par.value().statistics.refinement ).all_met );
            // Another order gives a similar mesh.
            const double ns = static_cast<double>( seq.value().statistics.tetrahedra );
            const double np = static_cast<double>( par.value().statistics.tetrahedra );
            EXPECT_LT( std::abs( np - ns ), 0.15 * ns );
        }

        TEST( RefineRounds, OptimizationImprovesLikeTheSequentialOne )
        {
            const auto m = test::box_mesh();
            const auto seq_o = options( 0.15, 1, 2, true );
            auto par_o = seq_o;
            par_o.optimization.regions = 8;
            const auto seq = generate( m.view(), seq_o );
            const auto par = generate( m.view(), par_o );
            ASSERT_TRUE( seq );
            ASSERT_TRUE( par );
            EXPECT_EQ( seq.value().statistics.optimization.parallel_rounds, 0u );
            EXPECT_GT( par.value().statistics.optimization.round_changes, 0u );
            EXPECT_EQ( seq.value().statistics.optimization.min_dihedral_before,
                       par.value().statistics.optimization.min_dihedral_before );
            EXPECT_GT( par.value().statistics.optimization.min_dihedral_after,
                       par.value().statistics.optimization.min_dihedral_before );
            EXPECT_GT( par.value().statistics.optimization.min_dihedral_after,
                       seq.value().statistics.optimization.min_dihedral_after - 5.0 );
        }

        TEST( RefineRounds, SplitSubfacetsInsideTheRegions )
        {
            // Subfacets are split in the rounds.
            const auto m = test::hollow_box_mesh();
            const auto seq = generate( m.view(), options( 0.3, 1, 2 ) );
            const auto ref = generate( m.view(), options( 0.3, 4, 1 ) );
            ASSERT_TRUE( seq );
            ASSERT_TRUE( ref );
            const auto& s = ref.value().statistics;
            EXPECT_GT( s.refinement.round_boundary_points, 0u );
            EXPECT_TRUE(
                report_unmet( seq.value().mesh, options( 0.3, 1, 2 ), seq.value().statistics.refinement ).all_met );
            // One tetrahedron can survive the insertion of its own circumcenter.
            const auto unmet =
                report_unmet( ref.value().mesh, options( 0.3, 4, 1 ), ref.value().statistics.refinement );
            EXPECT_LE( unmet.radius_edge_violations + unmet.size_violations, 2u );
            const auto boundary = []( const generate_result& x )
            {
                return static_cast<double>( x.statistics.refinement.segment_points +
                                            x.statistics.refinement.facet_points );
            };
            EXPECT_LT( std::abs( boundary( ref.value() ) - boundary( seq.value() ) ), 0.15 * boundary( seq.value() ) );
            for ( unsigned threads : { 2u, 3u } )
            {
                const auto r = generate( m.view(), options( 0.3, 4, threads ) );
                ASSERT_TRUE( r );
                expect_same_mesh( r.value(), ref.value() );
            }
        }

        TEST( RefineRounds, ConstraintsAndTheProtectionPassOfACurvedSurface )
        {
            // The poles have small angles, and many points lie on the surface.
            const auto m = test::uv_sphere_mesh( 20, 40 );
            const auto seq = generate( m.view(), options( 0.3, 1, 2 ) );
            const auto ref = generate( m.view(), options( 0.3, 4, 1 ) );
            ASSERT_TRUE( seq );
            ASSERT_TRUE( ref );
            const auto& r = ref.value().statistics.refinement;
            EXPECT_GT( r.protected_insertions, 0u );
            EXPECT_GT( r.round_boundary_points, 0u );
            const double ns = static_cast<double>( seq.value().statistics.tetrahedra );
            const double nr = static_cast<double>( ref.value().statistics.tetrahedra );
            EXPECT_LT( std::abs( nr - ns ), 0.15 * ns );
            EXPECT_EQ( report_unmet( ref.value().mesh, options( 0.3, 4, 1 ), r ).size_violations, 0u );
            for ( unsigned threads : { 2u, 3u } )
            {
                const auto other = generate( m.view(), options( 0.3, 4, threads ) );
                ASSERT_TRUE( other );
                expect_same_mesh( other.value(), ref.value() );
            }
        }

        TEST( RefineRounds, VertexIdsHaveNoGaps )
        {
            // Unused reserved points are removed.
            const auto m = test::hollow_box_mesh();
            const auto r = generate( m.view(), options( 0.35, 8, 2 ) );
            ASSERT_TRUE( r );
            const auto& mesh = r.value().mesh;
            const std::size_t n = mesh.coordinates.size() / 3;
            std::vector<char> used( n, 0 );
            for ( const index_t v : mesh.tetrahedra )
            {
                ASSERT_LT( v, n );
                used[ v ] = 1;
            }
            for ( std::size_t v = 0; v < n; ++v ) EXPECT_TRUE( used[ v ] ) << v;
            EXPECT_EQ( n, m.coords.size() / 3 + mesh.steiner_points.size() );
        }
    } // namespace
} // namespace tetramesh
