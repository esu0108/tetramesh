#include "meshes.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <set>
#include <vector>

namespace tetramesh
{
    namespace
    {
        generate_options merging( double tolerance = 1e-12 )
        {
            generate_options o;
            o.merge_coplanar_facets = true;
            o.coplanar_tolerance = tolerance;
            o.refinement.enabled = true;
            o.optimization.enabled = true;
            return o;
        }

        std::size_t group_count( const tet_mesh& mesh )
        {
            return std::set<index_t>( mesh.input_triangle_groups.begin(), mesh.input_triangle_groups.end() ).size();
        }

        std::size_t flat_tetrahedra( const tet_mesh& mesh )
        {
            quality_targets targets;
            targets.min_dihedral_deg = 10;
            return analyze( mesh, targets ).min_dihedral_violations;
        }

        TEST( MergeTilted, FacesOfAPlateAreMerged )
        {
            const auto m = test::tilted( test::box_mesh( 0, 0, 0, 1, 1, 0.05 ) );
            generate_options unrefined = merging( 0 );
            unrefined.refinement.enabled = false;
            const auto exact = generate( m.view(), unrefined );
            ASSERT_TRUE( exact ) << exact.error().message;
            EXPECT_GT( group_count( exact->mesh ), 6u );
            EXPECT_EQ( exact->mesh.coplanar_tolerance, 0 );

            const auto r = generate( m.view(), merging() );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( group_count( r->mesh ), 6u );
            EXPECT_GT( r->mesh.coplanar_tolerance, 0 );
            EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
            EXPECT_EQ( flat_tetrahedra( r->mesh ), 0u );
            EXPECT_LT( r->statistics.tetrahedra, 1000u );
            EXPECT_EQ( analyze( r->mesh, {} ).negative_jacobian, 0u );
        }

        TEST( MergeTilted, FloatCoordinatesNeedALargerTolerance )
        {
            const auto m = test::tilted( test::cylinder_mesh( 32, 1, 0.5 ), true );
            const auto r = generate( m.view(), merging( 3e-7 ) );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( group_count( r->mesh ), 34u );
            EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
            EXPECT_EQ( flat_tetrahedra( r->mesh ), 0u );
        }

        TEST( MergeTilted, ExactlyFlatFacesUseNoTolerance )
        {
            const auto m = test::cylinder_mesh( 32, 1, 0.5 );
            const auto r = generate( m.view(), merging() );
            const auto exact = generate( m.view(), merging( 0 ) );
            ASSERT_TRUE( r );
            ASSERT_TRUE( exact );
            EXPECT_EQ( r->mesh.coplanar_tolerance, 0 );
            EXPECT_EQ( r->mesh.tetrahedra, exact->mesh.tetrahedra );
            EXPECT_EQ( r->mesh.coordinates, exact->mesh.coordinates );
        }

        TEST( MergeTilted, ATooLargeToleranceStillGivesAValidMesh )
        {
            // The tolerance is as large as the triangles near the poles are high.
            const auto m = test::tilted( test::uv_sphere_mesh( 24, 48 ) );
            const auto r = generate( m.view(), merging( 1e-3 ) );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
        }

        TEST( MergeTilted, PointsBesideAHullFaceInItsPlane )
        {
            // When such a point is inserted, the tetrahedra below the coplanar hull faces of a cap
            // do not belong to the cavity.
            struct shape
            {
                int segments;
                double height;
                double radius;
            };
            for ( const shape& s : { shape{ 16, 0.1, 0.04 }, shape{ 24, 0.5, 0.1 } } )
            {
                test::mesh m = test::cylinder_mesh( s.segments, 1, s.height );
                // Marked circles on opposite sides.
                std::vector<imprint_area> areas;
                for ( const double side : { 1.0, -1.0 } )
                {
                    const double x = side * std::cos( 0.1 ), y = side * std::sin( 0.1 );
                    const auto volume = cylinder_volume( { x, y, 0.5 * s.height }, { x, y, 0 }, s.radius, 0.3 );
                    ASSERT_TRUE( volume );
                    areas.push_back( { { *volume }, 1 } );
                }
                const auto marked = imprint( m.view(), areas );
                ASSERT_TRUE( marked ) << marked.error().message;
                m.coords = marked->surface.coordinates;
                m.tris = marked->surface.triangles;
                const auto t = test::tilted( m, true );
                surface_mesh_view input = t.view();
                input.surface_ids = marked->surface.surface_ids;
                generate_options o;
                o.coplanar_tolerance = 3e-7;
                const auto r = generate( input, o );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_FALSE( r->statistics.exact_fallback ) << s.segments;
                EXPECT_TRUE( validate_mesh( r->mesh, input ).is_valid() );
            }
        }

        // The faces of the lowest slab are bent by 20 times the tolerance.
        TEST( MergeTilted, AlmostFlatFacesDoNotMultiplyTheTetrahedra )
        {
            const auto m = test::stacked_slabs_mesh( 10, 4 );
            generate_options o = merging();
            o.refinement.size.global_size = 0.15;
            const auto merged = generate( m.view(), o );
            ASSERT_TRUE( merged ) << merged.error().message;
            EXPECT_FALSE( merged->statistics.exact_fallback );
            EXPECT_FALSE( merged->statistics.refinement.budget_exhausted );
            EXPECT_LT( merged->statistics.tetrahedra, 30000u );
        }

        TEST( MergeTilted, CoordinatesRoundedToFloatAreMergedByDefault )
        {
            const auto m = test::tilted( test::box_mesh( 0, 0, 0, 1, 1, 0.05 ), true );
            generate_options o = merging();
            o.coplanar_tolerance = generate_options{}.coplanar_tolerance;
            const auto r = generate( m.view(), o );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_FALSE( r->statistics.exact_fallback );
            EXPECT_EQ( group_count( r->mesh ), 6u );
            EXPECT_EQ( flat_tetrahedra( r->mesh ), 0u );
            EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
        }

        TEST( MergeTilted, TheToleranceDoesNotDependOnThePosition )
        {
            const auto sphere = test::uv_sphere_mesh( 12, 24 );
            const auto at_origin = generate( sphere.view() );
            ASSERT_TRUE( at_origin ) << at_origin.error().message;
            auto far_away = sphere;
            for ( double& x : far_away.coords ) x += 0x1p24;
            const auto r = generate( far_away.view() );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_FALSE( r->statistics.exact_fallback );
            EXPECT_NEAR( r->mesh.coplanar_tolerance, at_origin->mesh.coplanar_tolerance, 1e-12 );
            EXPECT_EQ( group_count( r->mesh ), group_count( at_origin->mesh ) );
        }

        TEST( MergeTilted, FallbackIsReported )
        {
            const auto m = test::tilted( test::ellipsoid_mesh( 15, 30, 2, 1, 0.3 ) );
            generate_options o;
            const auto merged = generate( m.view(), o );
            ASSERT_TRUE( merged ) << merged.error().message;
            EXPECT_FALSE( merged->statistics.exact_fallback );
            EXPECT_GT( merged->mesh.coplanar_tolerance, 0 );
            o.coplanar_tolerance = 1e-3; // neighbors on the curved surface count as coplanar
            const auto fallback = generate( m.view(), o );
            ASSERT_TRUE( fallback ) << fallback.error().message;
            EXPECT_TRUE( fallback->statistics.exact_fallback );
            EXPECT_EQ( fallback->mesh.coplanar_tolerance, 0 );
            // Exact from the start.
            o.coplanar_tolerance = 0;
            const auto exact = generate( m.view(), o );
            ASSERT_TRUE( exact ) << exact.error().message;
            EXPECT_FALSE( exact->statistics.exact_fallback );
        }

        TEST( MergeTilted, InvalidTolerancesAreRejected )
        {
            const auto m = test::box_mesh();
            for ( const double tolerance : { -1e-12, 0.1, std::nan( "" ) } )
            {
                const auto r = generate( m.view(), merging( tolerance ) );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            }
        }

        TEST( MergeTilted, MeshesCanBeAdapted )
        {
            const auto m = test::tilted( test::cylinder_mesh( 24, 1, 0.5 ) );
            const auto g = generate( m.view(), merging() );
            ASSERT_TRUE( g ) << g.error().message;
            const auto check = [ & ]( const auto& r )
            {
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_EQ( r->mesh.coplanar_tolerance, g->mesh.coplanar_tolerance );
                EXPECT_EQ( group_count( r->mesh ), 26u );
                EXPECT_TRUE( validate_mesh( r->mesh, m.view() ).is_valid() );
            };
            adapt_options finer;
            finer.refinement.size.global_size = 0.2;
            check( refine_mesh( g->mesh, m.view(), finer ) );
            coarsen_options coarser;
            coarser.size.global_size = 1;
            check( coarsen_mesh( g->mesh, m.view(), coarser ) );
            anisotropic_options stretched;
            stretched.metric.function = []( const std::array<double, 3>& )
            {
                return metric_tensor{ 25, 4, 4, 0, 0, 0 };
            };
            check( adapt_anisotropic( g->mesh, m.view(), stretched ) );
        }

        TEST( MergeTilted, ValidatorChecksTheTolerance )
        {
            const auto m = test::tilted( test::box_mesh( 0, 0, 0, 1, 1, 0.3 ) );
            auto r = generate( m.view(), merging() );
            ASSERT_TRUE( r );
            r->mesh.coplanar_tolerance = 0;
            EXPECT_FALSE( validate_mesh( r->mesh, m.view() ).is_valid() );
        }
    } // namespace
} // namespace tetramesh
