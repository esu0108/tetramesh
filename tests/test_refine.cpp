#include "meshes.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <set>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        generate_options refined( double max_ratio, double h, std::size_t max_points = 0 )
        {
            generate_options o;
            o.refinement.emplace();
            o.refinement->max_radius_edge_ratio = max_ratio;
            o.refinement->size.global_size = h;
            o.refinement->max_points = max_points;
            o.merge_coplanar_facets = false;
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
            generate_options unrefined = refined( 2.0, 0.2 );
            unrefined.refinement.reset();
            const auto base = generate_ok( m, unrefined );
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
            o.refinement->size.balls.push_back( { { 0, 0, 0 }, 0.3, 0.08 } );
            o.refinement->size.global_size = 0.5;
            const auto r = generate_ok( m, o );
            EXPECT_EQ( analyze_size( r.mesh, o.refinement->size ).oversized, 0u );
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

        // Sizes much smaller than the tetrahedra around them.
        TEST( Refine, SmallDetailsOfTheSizeAreMet )
        {
            const auto with = []( std::vector<size_field::ball> balls, std::vector<size_field::box> boxes )
            {
                size_field f;
                f.global_size = 0.3;
                f.balls = std::move( balls );
                f.boxes = std::move( boxes );
                return f;
            };
            size_field function;
            function.function = []( const std::array<double, 3>& p, std::int32_t )
            {
                return 0.005 + 0.3 * std::hypot( p[ 0 ] - 0.5, p[ 1 ] - 0.5, p[ 2 ] - 1 );
            };
            const auto m = test::box_mesh();
            const std::size_t plain = generate_ok( m, refined( 2.0, 0.3 ) ).statistics.tetrahedra;
            for ( const size_field& f : { with( { { { 0.5, 0.5, 1 }, 0.05, 0.01 } }, {} ),                 // on a face
                                          with( { { { 0.5, 0.5, 1 }, 0.005, 0.002 } }, {} ),               //
                                          with( { { { 0.45, 0.55, 0.5 }, 0, 0.01 } }, {} ),                // a point
                                          with( { { { 0.45, 0.55, 0.5 }, 0.1, 0.02 } }, {} ),              // inside
                                          with( {}, { { { 0.2, 0.2, 0.49 }, { 0.6, 0.7, 0.5 }, 0.03 } } ), // a plate
                                          function } )
            {
                for ( const std::size_t regions : { 1u, 4u } )
                {
                    auto o = refined( 2.0, 0 );
                    o.refinement->size = f;
                    o.refinement->regions = regions;
                    const auto r = generate_ok( m, o );
                    EXPECT_GT( r.statistics.tetrahedra, plain + 100 );
                    const auto unmet = report_unmet( r.mesh, o, r.statistics.refinement );
                    EXPECT_EQ( unmet.size_violations, 0u );
                    // In rounds, a tetrahedron can survive the insertion of its own circumcenter.
                    EXPECT_LE( unmet.radius_edge_violations, regions == 1 ? 0u : 2u );
                    EXPECT_EQ( analyze_size( r.mesh, f ).oversized, 0u );
                }
            }
            // A mesh made without the ball misses it.
            auto with_ball = refined( 2.0, 0 );
            with_ball.refinement->size = with( { { { 0.45, 0.55, 0.5 }, 0.001, 0.01 } }, {} );
            const auto coarse = generate_ok( m, refined( 2.0, 0.3 ) );
            EXPECT_GE( report_unmet( coarse.mesh, with_ball, coarse.statistics.refinement ).size_violations, 1u );
            // One that does not reach the box changes nothing.
            auto o = refined( 2.0, 0 );
            o.refinement->size = with( { { { 0.5, 0.5, 1.2 }, 0.1, 0.01 } }, {} );
            EXPECT_EQ( generate_ok( m, o ).statistics.tetrahedra, plain );
        }

        TEST( Refine, SizeNearSurfacesAndSegments )
        {
            test::mesh m = test::box_mesh();
            m.add_segment( m.add_vertex( 0.2, 0.3, 0.4 ), m.add_vertex( 0.7, 0.6, 0.5 ) );
            surface_mesh_view input = m.view();
            // Of one side.
            std::vector<std::int32_t> ids( 12, 0 );
            ids[ 2 ] = ids[ 3 ] = 1;
            input.surface_ids = ids;
            const std::vector<index_t> segment{ 0 };
            for ( const size_field::patch& patch :
                  { surface_patch( input, 1, 0.05 ).value(), surface_patch( input, 1, 0.08, 0.1 ).value(),
                    segment_patch( input, segment, 0.02 ).value(),
                    segment_patch( input, segment, 0.04, 0.1 ).value() } )
            {
                for ( const std::size_t regions : { 1u, 4u } )
                {
                    auto o = refined( 2.0, 0.3 );
                    o.refinement->size.patches = { patch };
                    o.refinement->regions = regions;
                    const auto r = generate( input, o );
                    ASSERT_TRUE( r ) << r.error().message;
                    // A few that cannot be split without shorter edges may be left.
                    EXPECT_LT( report_unmet( r->mesh, o, r->statistics.refinement ).size_violations * 1000,
                               r->statistics.tetrahedra );
                    EXPECT_LT( analyze_size( r->mesh, o.refinement->size ).max_ratio, 1.6 );
                    // Only near the patch.
                    size_field everywhere;
                    everywhere.global_size = patch.size;
                    const auto fine = analyze_size( r->mesh, everywhere );
                    EXPECT_GT( fine.tetrahedra - fine.oversized, 500u );
                    EXPECT_GT( fine.oversized, 500u );
                    // Also as targets of a finished mesh.
                    if ( regions != 1 ) continue;
                    const auto coarse = generate( input, refined( 2.0, 0.3 ) );
                    ASSERT_TRUE( coarse );
                    EXPECT_FALSE( report_unmet( coarse->mesh, o, coarse->statistics.refinement ).all_met );
                    adapt_options a;
                    a.refinement = *o.refinement;
                    const auto adapted = refine_mesh( coarse->mesh, input, a );
                    ASSERT_TRUE( adapted ) << adapted.error().message;
                    EXPECT_EQ( analyze_size( adapted->mesh, o.refinement->size ).oversized, 0u );
                }
            }
        }

        TEST( Refine, GradationMakesTheSizeGrowSlowly )
        {
            const auto m = test::box_mesh();
            std::size_t previous = 0;
            for ( const double gradation : { 0.0, 0.5, 0.25 } )
            {
                auto o = refined( 2.0, 0.4 );
                o.refinement->size.balls = { { { 0.4, 0.5, 0.6 }, 0.02, 0.02 } };
                o.refinement->size.gradation = gradation;
                const auto r = generate_ok( m, o );
                EXPECT_TRUE( report_unmet( r.mesh, o, r.statistics.refinement ).all_met );
                EXPECT_EQ( analyze_size( r.mesh, o.refinement->size ).oversized, 0u );
                EXPECT_GT( 2 * r.statistics.tetrahedra, 3 * previous );
                previous = r.statistics.tetrahedra;
            }
        }

        TEST( Refine, RegionsOfDifferentSizes )
        {
            // The inner box is fine, around it is coarse.
            const auto m = test::hollow_box_mesh();
            const std::vector<region_seed> seeds{ { { 0.5, 0.5, 0.5 }, 1 }, { { 1.5, 1.5, 1.5 }, 2 } };
            std::size_t previous = 0;
            for ( const double gradation : { 0.0, 0.25 } )
                for ( const std::size_t regions : { 1u, 4u } )
                {
                    auto o = refined( 2.0, 0.8 );
                    o.region_seeds = seeds;
                    o.refinement->regions = regions;
                    o.refinement->size.regions = { { 2, 0.1 } };
                    o.refinement->size.gradation = gradation;
                    const auto r = generate_ok( m, o );
                    const auto unmet = report_unmet( r.mesh, o, r.statistics.refinement );
                    EXPECT_TRUE( unmet.all_met ) << unmet.size_violations << " " << unmet.radius_edge_violations;
                    EXPECT_EQ( analyze_size( r.mesh, o.refinement->size ).oversized, 0u );
                    if ( regions != 1 ) continue;
                    // The gradation around the region counts only in the report on a mesh.
                    if ( gradation == 0 )
                    {
                        auto graded = o;
                        graded.refinement->size.gradation = 0.25;
                        EXPECT_GT( report_unmet( r.mesh, graded, r.statistics.refinement ).size_violations, 10u );
                        EXPECT_GT( analyze_size( r.mesh, graded.refinement->size ).oversized, 10u );
                    }
                    EXPECT_GT( 5 * r.statistics.tetrahedra, 6 * previous );
                    previous = r.statistics.tetrahedra;
                }
        }

        TEST( Refine, SizeFunctionWithAJump )
        {
            auto o = refined( 2.0, 0 );
            o.refinement->size.function = []( const std::array<double, 3>& p, std::int32_t )
            {
                return p[ 0 ] < 0.25 ? 0.03 : 0.6;
            };
            const auto r = generate_ok( test::box_mesh( 0, 0, 0, 0.7, 0.7, 0.7 ), o );
            // The refinement does not know of the jump in advance, so a few can remain.
            EXPECT_LE( 10000 * analyze_size( r.mesh, o.refinement->size ).oversized, r.statistics.tetrahedra );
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
            // Each of the two can be off the faces by the tolerance.
            const auto points = geometry::to_points( m.coords );
            double area = 0;
            for ( std::size_t t = 0; t < m.tris.size(); t += 3 )
            {
                const auto &a = points[ m.tris[ t ] ], &b = points[ m.tris[ t + 1 ] ], &c = points[ m.tris[ t + 2 ] ];
                area += geometry::length( geometry::triangle_normal( a, b, c ) ) / 2;
            }
            const double volume = analyze( before.mesh, {} ).total_volume;
            EXPECT_NEAR( analyze( after.mesh, {} ).total_volume, volume,
                         1e-12 * volume + 2 * area * before.mesh.coplanar_tolerance );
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
                o.optimization.emplace();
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
                o.coplanar_tolerance = 0; // with a tolerance, no tetrahedron is that flat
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
            o.coplanar_tolerance = 0;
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

        TEST( Refine, NarrowTrianglesDoNotFillTheMesh )
        {
            // The triangles next to the poles are up to 18 times as long as wide.
            const auto m = test::uv_sphere_mesh( 55, 110 );
            for ( const std::size_t regions : { 1u, 4u } )
            {
                auto o = refined( 2.0, 0 );
                o.refinement->regions = regions;
                const auto r = generate_ok( m, o );
                EXPECT_LT( r.statistics.tetrahedra, 65000u );
                EXPECT_FALSE( r.mesh.diagnostics.protected_segments.empty() );
            }
        }

        TEST( Refine, TrianglesAreNarrowOnlyRelativeToTheSize )
        {
            // The sides are triangles of 0.1 x 2.
            const auto m = test::cylinder_mesh( 64, 1.0, 2.0 );
            EXPECT_TRUE( generate_ok( m, refined( 2.0, 0.2 ) ).mesh.diagnostics.protected_segments.empty() );
            const auto large = generate_ok( m, refined( 2.0, 0.6 ) );
            EXPECT_FALSE( large.mesh.diagnostics.protected_segments.empty() );
            // Merged with its neighbor, no triangle is narrow.
            auto o = refined( 2.0, 0.6 );
            o.merge_coplanar_facets = true;
            EXPECT_TRUE( generate_ok( m, o ).mesh.diagnostics.protected_segments.empty() );
        }

        // The recovery leaves segments that keep the mesh from being Delaunay. The refinement splits
        // them.
        TEST( Refine, SegmentsDoNotKeepTheMeshFromBeingDelaunay )
        {
            const auto m = test::ellipsoid_mesh( 20, 40, 1.0, 1.0, 0.1 );
            const auto r = generate_ok( m, refined( 2.0, 0.3 ) );
            const tet_mesh& mesh = r.mesh;
            const auto position = [ & ]( index_t v )
            {
                return geometry::point3d{ mesh.coordinates[ 3 * std::size_t{ v } ],
                                          mesh.coordinates[ 3 * std::size_t{ v } + 1 ],
                                          mesh.coordinates[ 3 * std::size_t{ v } + 2 ] };
            };
            std::size_t faces = 0, not_delaunay = 0;
            const std::size_t n = mesh.tetrahedra.size() / 4;
            for ( std::size_t t = 0; t < n; ++t )
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t neighbor = mesh.neighbors[ 4 * t + i ];
                    if ( neighbor == invalid_index || neighbor < t ) continue;
                    const index_t* a = &mesh.tetrahedra[ 4 * t ];
                    const index_t* b = &mesh.tetrahedra[ 4 * std::size_t{ neighbor } ];
                    const index_t apex = *std::find_if( b, b + 4,
                                                        [ & ]( index_t v )
                                                        {
                                                            return std::find( a, a + 4, v ) == a + 4;
                                                        } );
                    ++faces;
                    not_delaunay +=
                        geometry::insphere( position( a[ 0 ] ), position( a[ 1 ] ), position( a[ 2 ] ),
                                            position( a[ 3 ] ), position( apex ) ) == geometry::sign::positive
                            ? 1u
                            : 0u;
                }
            EXPECT_GT( faces, 1000u );
            EXPECT_LT( 200 * not_delaunay, faces ) << not_delaunay;
        }

        TEST( Refine, SidesOfThinPlatesAreRefined )
        {
            // The sides are as narrow as the plate is thin.
            auto o = refined( 2.0, 0 );
            o.merge_coplanar_facets = true; // otherwise, their diagonals make small angles
            const auto r = generate_ok( test::box_mesh( 0, 0, 0, 1, 1, 0.05 ), o );
            EXPECT_TRUE( r.mesh.diagnostics.protected_segments.empty() );
            quality_targets targets;
            targets.min_dihedral_deg = 10;
            const auto q = analyze( r.mesh, targets );
            EXPECT_LT( q.min_dihedral_violations * 10, r.statistics.tetrahedra );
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
            o.refinement->size.global_size = -1;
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
                // ( 1 - V ) * 8 + W / 0.05^3 with the volume V of the ball, and W with a layer
                // of 0.05 around it.
                auto o = refined( 2.0, 0.5 );
                o.refinement->size.balls.push_back( { { 0.5, 0.5, 0.5 }, 0.25, 0.05 } );
                const double v = 4.0 / 3.0 * std::numbers::pi * 0.25 * 0.25 * 0.25;
                const double w = 4.0 / 3.0 * std::numbers::pi * 0.3 * 0.3 * 0.3;
                const double expected = fixed + 40.0 * ( ( 1 - v ) * 8.0 + w / ( 0.05 * 0.05 * 0.05 ) );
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
                // Too small to be found by samples.
                auto o = refined( 2.0, 0.5 );
                o.refinement->size.balls.push_back( { { 0.3, 0.4, 0.5 }, 0.004, 0.001 } );
                const double expected = fixed + 40.0 * ( 8.0 + 4.0 / 3.0 * std::numbers::pi * 125 );
                const auto r = generate_ok( m, o );
                EXPECT_NEAR( static_cast<double>( r.statistics.refinement.point_budget ), expected,
                             0.1 * ( expected - fixed ) );
            }
            {
                // The layer on a side of the box, of area 1.
                auto o = refined( 2.0, 0.5 );
                surface_mesh_view input = m.view();
                std::vector<std::int32_t> ids( 12, 0 );
                ids[ 2 ] = ids[ 3 ] = 1;
                input.surface_ids = ids;
                o.refinement->size.patches = { surface_patch( input, 1, 0.1 ).value() };
                const auto r = generate( input, o );
                ASSERT_TRUE( r );
                const double expected = fixed + 40.0 * ( 8.0 + 2 * 0.1 / ( 0.1 * 0.1 * 0.1 ) );
                EXPECT_NEAR( static_cast<double>( r->statistics.refinement.point_budget ), expected, 1 );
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
