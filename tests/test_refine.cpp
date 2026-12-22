#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <numbers>
#include <set>

namespace tetramesh
{
    namespace
    {
        generate_options refined( double max_ratio, double h, std::size_t max_points = 0 )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.max_radius_edge_ratio = max_ratio;
            o.refinement.size.global_size = h;
            o.refinement.max_points = max_points;
            return o;
        }

        generate_result generate_ok( const test::mesh& m, const generate_options& o )
        {
            auto r = generate( m.view(), o );
            EXPECT_TRUE( r ) << ( r ? "" : r.error().message );
            if ( !r ) return {};
            const auto v = validate_mesh( r.value().mesh, m.view() );
            EXPECT_TRUE( v.is_valid() ) << ( v.issues.empty() ? "" : v.issues.front().detail );
            return std::move( r ).value();
        }

        std::set<std::int32_t> regions_of( const tet_mesh& m )
        {
            return { m.tetrahedron_regions.begin(), m.tetrahedron_regions.end() };
        }

        TEST( Refine, DisabledByDefault )
        {
            const auto m = test::box_mesh();
            const auto r = generate_ok( m, {} );
            EXPECT_EQ( r.statistics.refinement.segment_points + r.statistics.refinement.facet_points +
                           r.statistics.refinement.interior_points,
                       0u );
            EXPECT_EQ( r.statistics.refinement.flips, 0u );
            EXPECT_EQ( r.statistics.optimization.passes, 0u );
        }

        TEST( Refine, CubeMeetsSizeAndShape )
        {
            const auto m = test::box_mesh();
            const auto r = generate_ok( m, refined( 2.0, 0.2 ) );
            const auto& st = r.statistics;
            EXPECT_FALSE( st.refinement.budget_exhausted );
            EXPECT_GT( st.refinement.interior_points, 0u );
            EXPECT_GT( st.refinement.facet_points, 0u );
            EXPECT_GT( st.refinement.segment_points, 0u );
            size_field f;
            f.global_size = 0.2;
            EXPECT_EQ( analyze_size( r.mesh, f ).oversized, 0u );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            const auto q = analyze( r.mesh, t );
            EXPECT_EQ( q.radius_edge_violations, 0u );
            EXPECT_EQ( q.non_positive_volume, 0u );
            EXPECT_NEAR( q.total_volume, 1.0, 1e-12 );
            const auto base = generate_ok( m, {} );
            EXPECT_EQ( r.mesh.steiner_points.size(), base.mesh.steiner_points.size() + st.refinement.segment_points +
                                                         st.refinement.facet_points + st.refinement.interior_points );
            std::size_t interior = 0;
            for ( const auto& s : r.mesh.steiner_points ) interior += s.kind == steiner_kind::interior ? 1 : 0;
            EXPECT_EQ( interior, st.refinement.interior_points );
        }

        TEST( Refine, ShapeOnlyImprovesRadiusEdgeRatio )
        {
            const auto m = test::uv_sphere_mesh( 8, 16 );
            const auto before = generate_ok( m, {} );
            const auto after = generate_ok( m, refined( 2.0, 0 ) );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            const auto qb = analyze( before.mesh, t );
            const auto qa = analyze( after.mesh, t );
            EXPECT_LT( qa.radius_edge_violations, qb.radius_edge_violations );
            EXPECT_NEAR( qa.total_volume, qb.total_volume, 1e-12 * qb.total_volume );
        }

        TEST( Refine, LocalSizeFromBallsAndRegions )
        {
            const auto m = test::box_mesh();
            generate_options o = refined( 0, 0 );
            o.refinement.size.balls.push_back( { { 0, 0, 0 }, 0.3, 0.08 } );
            o.refinement.size.global_size = 0.5;
            const auto r = generate_ok( m, o );
            EXPECT_EQ( analyze_size( r.mesh, o.refinement.size ).oversized, 0u );
            std::size_t near = 0, far = 0;
            for ( std::size_t t = 0; t < r.mesh.tetrahedra.size() / 4; ++t )
            {
                double c[ 3 ] = { 0, 0, 0 };
                for ( int k = 0; k < 4; ++k )
                    for ( int d = 0; d < 3; ++d )
                        c[ d ] +=
                            0.25 * r.mesh.coordinates[ 3 * r.mesh.tetrahedra[ 4 * t + static_cast<std::size_t>( k ) ] +
                                                       static_cast<std::size_t>( d ) ];
                const double dist = std::sqrt( c[ 0 ] * c[ 0 ] + c[ 1 ] * c[ 1 ] + c[ 2 ] * c[ 2 ] );
                if ( dist < 0.3 ) ++near;
                if ( dist > 1.2 ) ++far;
            }
            EXPECT_GT( near, far );
        }

        TEST( Refine, HollowBoxKeepsRegionsAndVolume )
        {
            const auto m = test::hollow_box_mesh();
            const auto before = generate_ok( m, {} );
            const auto after = generate_ok( m, refined( 2.0, 0.5 ) );
            EXPECT_EQ( regions_of( before.mesh ), regions_of( after.mesh ) );
            const auto qb = analyze( before.mesh, {} );
            const auto qa = analyze( after.mesh, {} );
            EXPECT_NEAR( qa.total_volume, qb.total_volume, 1e-12 * qb.total_volume );
            size_field f;
            f.global_size = 0.5;
            EXPECT_EQ( analyze_size( after.mesh, f ).oversized, 0u );
        }

        TEST( Refine, InterfacesBetweenRegionsArePreserved )
        {
            const auto m = test::stacked_slabs_mesh( 73, 4 );
            const auto before = generate_ok( m, {} );
            const auto after = generate_ok( m, refined( 2.0, 0, 1500 ) );
            EXPECT_EQ( regions_of( before.mesh ), regions_of( after.mesh ) );
            EXPECT_NEAR( analyze( after.mesh, {} ).total_volume, analyze( before.mesh, {} ).total_volume,
                         1e-12 * analyze( before.mesh, {} ).total_volume );
        }

        TEST( Refine, BudgetIsReported )
        {
            const auto m = test::box_mesh();
            const auto r = generate_ok( m, refined( 2.0, 0.05, 20 ) );
            EXPECT_TRUE( r.statistics.refinement.budget_exhausted );
            size_field f;
            f.global_size = 0.05;
            EXPECT_GT( analyze_size( r.mesh, f ).oversized, 0u ); // unmet, and reported
        }

        TEST( Refine, SmallInputAnglesTerminateWithUnmetConstraintsReported )
        {
            // Very acute tips: the refinement must stop and report the rest.
            const auto m = test::star_prism_mesh( 200 );
            const auto r = generate_ok( m, refined( 2.0, 0 ) );
            EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
            EXPECT_GT( r.statistics.refinement.protected_skips, 0u );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            const auto q = analyze( r.mesh, t );
            EXPECT_EQ( q.non_positive_volume, 0u );
            EXPECT_GT( q.radius_edge_violations, 0u );
        }

        TEST( Refine, EllipsoidAndCylinder )
        {
            for ( const auto& m :
                  { test::ellipsoid_mesh( 10, 20, 2.0, 1.0, 0.5 ), test::cylinder_mesh( 24, 1.0, 2.0 ) } )
            {
                auto o = refined( 2.0, 0.4 );
                o.optimization.enabled = true;
                o.merge_coplanar_facets = true;
                const auto r = generate_ok( m, o );
                EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
                size_field f;
                f.global_size = 0.4;
                EXPECT_EQ( analyze_size( r.mesh, f ).oversized, 0u );
                EXPECT_EQ( r.statistics.rounding.inverted_after, 0u );
                EXPECT_EQ( analyze( r.mesh ).negative_jacobian, 0u );
            }
        }

        // Rounding inverts a few flat tetrahedra on a curved surface.
        TEST( Refine, RoundingInversionsAreRepaired )
        {
            const auto m = test::ellipsoid_mesh( 10, 20, 2.0, 1.0, 0.5 );
            for ( const bool merge : { false, true } )
            {
                auto o = refined( 2.0, 0.4 );
                o.merge_coplanar_facets = merge;
                o.repair_rounding = false;
                const auto off = generate_ok( m, o );
                ASSERT_GT( off.statistics.rounding.inverted_after, 0u ); // some are inverted
                EXPECT_GE( analyze( off.mesh ).non_positive_volume,
                           off.statistics.rounding.inverted_after ); // also counts flat ones that are exactly positive
                o.repair_rounding = true;
                const auto on = generate_ok( m, o );
                EXPECT_EQ( on.statistics.rounding.inverted_before_repair, off.statistics.rounding.inverted_after );
                EXPECT_EQ( on.statistics.rounding.inverted_after, 0u );
                EXPECT_EQ( analyze( on.mesh ).negative_jacobian, 0u );
                size_field f;
                f.global_size = 0.4;
                EXPECT_EQ( analyze_size( on.mesh, f ).oversized, 0u );
            }
            // This one needs the insertion of points.
            auto o = refined( 2.0, 0.25 );
            o.merge_coplanar_facets = true;
            const auto fine = generate_ok( test::ellipsoid_mesh( 15, 30, 2.0, 1.0, 0.3 ), o );
            EXPECT_GT( fine.statistics.rounding.inverted_before_repair, 0u );
            EXPECT_GT( fine.statistics.rounding.repair_points, 0u );
            EXPECT_EQ( fine.statistics.rounding.inverted_after, 0u );
        }

        TEST( Refine, ThinLayersDoNotRunIntoTheBudget )
        {
            // Otherwise the two sides of a thin layer split each other.
            const auto m = test::stacked_slabs_mesh( 73, 8 );
            const auto r = generate_ok( m, refined( 2.0, 0 ) );
            EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
            EXPECT_LT( r.statistics.tetrahedra, 30000u );
        }

        TEST( Refine, ShapeRefinementContinuesNextToProtectedVertices )
        {
            // Circumcenters near the protection regions are still inserted where
            // possible.
            const auto m = test::uv_sphere_mesh( 20, 40 );
            const auto r = generate_ok( m, refined( 2.0, 0 ) );
            EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
            EXPECT_FALSE( r.mesh.diagnostics.protected_vertices.empty() );
            EXPECT_GT( r.statistics.refinement.protected_insertions, 0u );
            EXPECT_LT( r.statistics.tetrahedra, 30000u );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            EXPECT_LT( analyze( r.mesh, t ).radius_edge_violations, 600u );
        }

        TEST( Refine, NarrowWedgesDoNotRunIntoTheBudget )
        {
            // Wedges of about 2 degrees along the tips.
            const auto m = test::star_prism_mesh( 200 );
            auto o = refined( 2.0, 0.6 );
            o.merge_coplanar_facets = true;
            const auto r = generate_ok( m, o );
            EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
            EXPECT_EQ( r.mesh.diagnostics.protected_segments.size(), 2u * 200u ); // the tips
            EXPECT_EQ( r.mesh.diagnostics.protected_segment_radii.size(), 200u );
            EXPECT_LT( r.statistics.tetrahedra, 60000u );
            const auto u = report_unmet( r.mesh, o, r.statistics.refinement );
            for ( const auto& t : u.tetrahedra )
            {
                if ( t.size )
                {
                    EXPECT_EQ( t.cause, unmet_cause::acute_input_angle ) << "tetrahedron " << t.tetrahedron;
                }
            }
        }

        TEST( Refine, TerminationDoesNotDependOnProcessingOrder )
        {
            // Another order of the triangles must give a similar mesh.
            const auto base = test::star_prism_mesh();
            for ( std::size_t shift : { 1u, 7u, 13u } )
            {
                test::mesh m = base;
                const std::size_t n = m.tris.size() / 3;
                for ( std::size_t t = 0; t < n; ++t )
                {
                    const std::size_t s = ( t * shift + 5 ) % n;
                    const std::size_t r = ( t + shift ) % 3; // rotated vertices
                    for ( std::size_t k = 0; k < 3; ++k ) m.tris[ 3 * t + k ] = base.tris[ 3 * s + ( k + r ) % 3 ];
                }
                const auto r = generate_ok( m, refined( 2.0, 0 ) );
                EXPECT_FALSE( r.statistics.refinement.budget_exhausted ) << "shift " << shift;
                EXPECT_EQ( analyze( r.mesh, {} ).non_positive_volume, 0u );
            }
        }

        TEST( Refine, InvalidSizeFieldIsRejected )
        {
            const auto m = test::box_mesh();
            auto o = refined( 2.0, 0 );
            o.refinement.size.global_size = -1;
            const auto r = generate( m.view(), o );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            EXPECT_EQ( r.error().stage, failure_stage::input_validation );
        }

        TEST( Refine, PointBudgetFollowsTheSizeField )
        {
            const auto m = test::box_mesh();
            const std::size_t fixed = 64 * 8 + 100000;
            {
                // The integral is the volume / h^3 = 8.
                const auto r = generate_ok( m, refined( 2.0, 0.5 ) );
                EXPECT_NEAR( static_cast<double>( r.statistics.refinement.point_budget ), fixed + 40.0 * 8.0, 1.0 );
            }
            {
                // ( 1 - V ) * 8 + V / 0.05^3 with the volume V of the ball.
                auto o = refined( 2.0, 0.5 );
                o.refinement.size.balls.push_back( { { 0.5, 0.5, 0.5 }, 0.25, 0.05 } );
                const double v = 4.0 / 3.0 * std::numbers::pi * 0.25 * 0.25 * 0.25;
                const double expected = fixed + 40.0 * ( ( 1 - v ) * 8.0 + v / ( 0.05 * 0.05 * 0.05 ) );
                std::size_t budget[ 2 ] = {};
                for ( unsigned threads : { 1u, 4u } )
                {
                    o.threads = threads;
                    const auto r = generate_ok( m, o );
                    budget[ threads == 1 ? 0 : 1 ] = r.statistics.refinement.point_budget;
                    EXPECT_FALSE( r.statistics.refinement.budget_exhausted );
                }
                EXPECT_NEAR( static_cast<double>( budget[ 0 ] ), expected, 0.05 * ( expected - fixed ) );
                EXPECT_EQ( budget[ 0 ], budget[ 1 ] ); // the same for every number of threads
            }
            {
                // No size: the fixed part.
                const auto r = generate_ok( m, refined( 2.0, 0 ) );
                EXPECT_EQ( r.statistics.refinement.point_budget, fixed );
            }
            {
                const auto r = generate_ok( m, refined( 2.0, 0.5, 12345 ) );
                EXPECT_EQ( r.statistics.refinement.point_budget, 12345u );
            }
        }
    } // namespace
} // namespace tetramesh
