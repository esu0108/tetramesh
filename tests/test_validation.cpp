#include "meshes.hpp"

#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <limits>

namespace tetramesh
{
    namespace
    {
        using test::mesh;

        validation_report run( const mesh& m, const validation_options& opt = {} )
        {
            auto r = validate_surface( m.view(), opt );
            EXPECT_TRUE( r.has_value() );
            return r.value();
        }

        bool skipped( const validation_report& r, validation_check c )
        {
            for ( auto s : r.skipped_checks )
                if ( s == c ) return true;
            return false;
        }

        TEST( ValidateSurface, ValidShapes )
        {
            struct test_case
            {
                const char* name;
                mesh shape;
                std::size_t components;
            };
            mesh two_boxes = test::box_mesh();
            two_boxes.append( test::box_mesh( 5, 0, 0 ) );
            test_case cases[] = {
                { "tetrahedron", test::tetrahedron_mesh(), 1 },
                { "cube", test::box_mesh(), 1 },
                { "flat box", test::box_mesh( -1e6, 3, 7, 1e-3, 2e5, 1 ), 1 },
                { "sphere", test::uv_sphere_mesh( 12, 24 ), 1 },
                { "fine sphere", test::uv_sphere_mesh( 40, 80, 1e-3 ), 1 },
                { "hollow box", test::hollow_box_mesh(), 2 },
                { "two boxes", two_boxes, 2 },
            };
            for ( const auto& c : cases )
            {
                const auto r = run( c.shape );
                EXPECT_TRUE( r.is_valid() )
                    << c.name << ": " << ( r.issues.empty() ? "" : to_string( r.issues[ 0 ].kind ) );
                EXPECT_EQ( r.component_count, c.components ) << c.name;
                EXPECT_EQ( r.warning_count, 0u ) << c.name;
            }
        }

        TEST( ValidateSurface, BoxesSeparatedByOneUlpAreValid )
        {
            mesh m = test::box_mesh();
            m.append( test::box_mesh( std::nextafter( 1.0, 2.0 ), 0, 0 ) );
            EXPECT_TRUE( run( m ).is_valid() );
        }

        TEST( ValidateSurface, MalformedViewIsAnError )
        {
            const double coords[ 4 ] = { 0, 0, 0, 1 };
            const index_t tris[ 3 ] = { 0, 0, 0 };
            auto r = validate_surface( { coords, tris } );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
        }

        TEST( ValidateSurface, EmptyMesh )
        {
            const auto r = run( mesh{} );
            EXPECT_EQ( r.count( issue_kind::empty_mesh ), 1u );
            EXPECT_FALSE( r.is_valid() );
        }

        TEST( ValidateSurface, OpenBoundary )
        {
            mesh m = test::box_mesh();
            m.tris.resize( m.tris.size() - 3 );
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::open_boundary_edge ), 3u );
            EXPECT_EQ( r.error_count, 3u );
        }

        TEST( ValidateSurface, InconsistentOrientation )
        {
            mesh m = test::box_mesh();
            std::swap( m.tris[ 1 ], m.tris[ 2 ] ); // flip triangle 0
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::inconsistent_orientation ), 3u );
        }

        TEST( ValidateSurface, DuplicateTriangle )
        {
            mesh m = test::box_mesh();
            m.add_triangle( m.tris[ 0 ], m.tris[ 1 ], m.tris[ 2 ] );
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::duplicate_triangle ), 1u );
            EXPECT_EQ( r.count( issue_kind::non_manifold_edge ), 3u );
        }

        TEST( ValidateSurface, NonManifoldEdgeFin )
        {
            mesh m = test::box_mesh();
            const index_t extra = m.add_vertex( 0.5, 0.5, 2.0 );
            m.add_triangle( 4, 5, extra ); // a fin on the edge 4-5
            const auto r = run( m );
            EXPECT_GE( r.count( issue_kind::non_manifold_edge ), 1u );
        }

        TEST( ValidateSurface, NonManifoldVertexBowtie )
        {
            mesh m = test::tetrahedron_mesh();
            mesh other = test::tetrahedron_mesh();
            for ( double& c : other.coords ) c = -c; // mirrored
            for ( std::size_t t = 0; t < other.tris.size(); t += 3 )
                std::swap( other.tris[ t + 1 ], other.tris[ t + 2 ] );
            // Vertex 0 is shared.
            const index_t off = m.vertex_count() - 1;
            for ( std::size_t i = 3; i < other.coords.size(); ++i ) m.coords.push_back( other.coords[ i ] );
            for ( index_t v : other.tris ) m.tris.push_back( v == 0 ? 0 : v + off );
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::non_manifold_vertex ), 1u );
            EXPECT_EQ( r.count( issue_kind::self_intersection ), 0u ); // they only touch
            EXPECT_EQ( r.count( issue_kind::open_boundary_edge ), 0u );
        }

        TEST( ValidateSurface, DegenerateTriangleSkipsSelfIntersection )
        {
            mesh m;
            m.add_vertex( 0, 0, 0 );
            m.add_vertex( 1, 0, 0 );
            m.add_vertex( 2, 0, 0 );
            m.add_triangle( 0, 1, 2 );
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::degenerate_triangle ), 1u );
            EXPECT_TRUE( skipped( r, validation_check::self_intersection ) );
        }

        TEST( ValidateSurface, RepeatedVertexInTriangle )
        {
            mesh m = test::box_mesh();
            m.tris[ 2 ] = m.tris[ 0 ];
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::repeated_vertex_in_triangle ), 1u );
            EXPECT_TRUE( skipped( r, validation_check::topology ) );
        }

        TEST( ValidateSurface, DuplicateAndUnreferencedVertex )
        {
            mesh m = test::box_mesh();
            m.add_vertex( 0, 0, 0 ); // the position of vertex 0, unused
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::duplicate_vertex ), 1u );
            EXPECT_EQ( r.count( issue_kind::unreferenced_vertex ), 1u );
            EXPECT_EQ( r.warning_count, 1u );
            EXPECT_EQ( r.error_count, 1u );
        }

        TEST( ValidateSurface, UnreferencedVertexAloneIsOnlyAWarning )
        {
            mesh m = test::box_mesh();
            m.add_vertex( 9, 9, 9 );
            const auto r = run( m );
            EXPECT_TRUE( r.is_valid() );
            EXPECT_EQ( r.warning_count, 1u );
        }

        TEST( ValidateSurface, NonFiniteCoordinate )
        {
            mesh m = test::box_mesh();
            m.coords[ 4 ] = std::numeric_limits<double>::quiet_NaN();
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::non_finite_coordinate ), 1u );
            EXPECT_TRUE( skipped( r, validation_check::geometry ) );
            EXPECT_EQ( to_error( r ).code, error_code::invalid_input );
        }

        TEST( ValidateSurface, CoordinateOutOfRangeIsNumericalFailure )
        {
            mesh m = test::box_mesh( 0, 0, 0, 1e300, 1, 1 );
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::coordinate_out_of_range ), 4u );
            EXPECT_EQ( to_error( r ).code, error_code::numerical_failure );
        }

        TEST( ValidateSurface, IndexOutOfRangeSkipsEverything )
        {
            mesh m = test::box_mesh();
            m.tris[ 5 ] = 100;
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::index_out_of_range ), 1u );
            EXPECT_EQ( r.skipped_checks.size(), 3u );
        }

        TEST( ValidateSurface, OverlappingBoxesSelfIntersect )
        {
            mesh m = test::box_mesh();
            m.append( test::box_mesh( 0.5, 0.25, 0.125 ) );
            EXPECT_GT( run( m ).count( issue_kind::self_intersection ), 0u );
        }

        TEST( ValidateSurface, TouchingBoxesSelfIntersect )
        {
            // Touching without shared vertices counts.
            mesh m = test::box_mesh();
            m.append( test::box_mesh( 1, 0.5, 0.5 ) );
            EXPECT_GT( run( m ).count( issue_kind::self_intersection ), 0u );
        }

        TEST( ValidateSurface, NestedBoxTouchingFromInside )
        {
            // A cavity that touches the outer box.
            mesh m = test::box_mesh( 0, 0, 0, 3, 3, 3 );
            m.append( test::box_mesh( 1, 1, 0, 1, 1, 1 ), true );
            EXPECT_GT( run( m ).count( issue_kind::self_intersection ), 0u );
        }

        TEST( ValidateSurface, TouchingExactlyAtBoundingBoxBoundary )
        {
            // The only contact is a point where the boxes of both triangles end; for each
            // axis and in both orders.
            const double base[ 6 ][ 3 ] = { { 0, 0, 0 },  { 1, 0, 0 }, { 0, 1, 0 },
                                            { 1, 0, -1 }, { 1, 0, 1 }, { 2, 1, 0 } };
            for ( int shift = 0; shift < 3; ++shift )
            {
                for ( double sign : { 1.0, -1.0 } )
                {
                    mesh m;
                    for ( const auto& v : base )
                    {
                        m.add_vertex( sign * v[ ( 0 + shift ) % 3 ], sign * v[ ( 1 + shift ) % 3 ],
                                      sign * v[ ( 2 + shift ) % 3 ] );
                    }
                    m.add_triangle( 0, 1, 2 );
                    m.add_triangle( 3, 4, 5 );
                    EXPECT_EQ( run( m ).count( issue_kind::self_intersection ), 1u )
                        << "shift " << shift << " sign " << sign;
                }
            }
        }

        TEST( ValidateSurface, VertexAdjacentTrianglesPiercing )
        {
            mesh m;
            const index_t v = m.add_vertex( 0, 0, 0 );
            const index_t a = m.add_vertex( 4, 0, 0 );
            const index_t b = m.add_vertex( 0, 4, 0 );
            const index_t c = m.add_vertex( 1, 1, -1 );
            const index_t d = m.add_vertex( 1, 1, 1 );
            m.add_triangle( v, a, b );
            m.add_triangle( v, c, d );
            EXPECT_EQ( run( m ).count( issue_kind::self_intersection ), 1u );
        }

        TEST( ValidateSurface, FoldedAdjacentTriangles )
        {
            mesh m;
            m.add_vertex( 0, 0, 0 );
            m.add_vertex( 1, 0, 0 );
            m.add_vertex( 0, 1, 0 );
            m.add_vertex( 2, 1, 0 );
            m.add_triangle( 0, 1, 2 );
            m.add_triangle( 1, 0, 3 ); // folds back over triangle 0
            const auto r = run( m );
            EXPECT_EQ( r.count( issue_kind::self_intersection ), 1u );
            EXPECT_EQ( r.count( issue_kind::inconsistent_orientation ), 0u );
        }

        TEST( ValidateSurface, IssueStorageIsTruncated )
        {
            mesh m = test::box_mesh();
            m.tris.resize( m.tris.size() - 6 ); // open edges
            validation_options opt;
            opt.max_stored_issues = 2;
            const auto r = run( m, opt );
            EXPECT_TRUE( r.truncated );
            EXPECT_EQ( r.issues.size(), 2u );
            EXPECT_GT( r.error_count, 2u );
        }

        TEST( ValidateSurface, WarningsDoNotCrowdOutErrors )
        {
            mesh m = test::box_mesh();
            for ( int i = 0; i < 10; ++i ) m.add_vertex( 5.0 + i, 5.0, 5.0 ); // warnings
            m.tris.resize( m.tris.size() - 3 );                               // errors
            validation_options opt;
            opt.max_stored_issues = 4;
            const auto r = run( m, opt );
            EXPECT_TRUE( r.truncated );
            EXPECT_EQ( r.warning_count, 10u );
            EXPECT_GT( r.error_count, 0u );
            std::size_t errors = 0, warnings = 0;
            for ( const auto& i : r.issues ) ( i.severity == issue_severity::error ? errors : warnings ) += 1;
            EXPECT_EQ( warnings, 4u );
            EXPECT_EQ( errors, std::min<std::size_t>( 4, r.error_count ) );
            EXPECT_GE( r.count( issue_kind::open_boundary_edge ), 1u );
        }

        TEST( ValidateSurface, TheReportDoesNotDependOnTheThreads )
        {
            mesh m = test::uv_sphere_mesh( 60, 120, 1 );
            m.append( test::uv_sphere_mesh( 50, 90, 1.0005 ) );                     // intersections
            for ( std::size_t k = 0; k < 30; ++k ) m.tris.push_back( m.tris[ k ] ); // duplicates
            m.tris.resize( m.tris.size() - 3 );
            validation_options opt;
            opt.threads = 1;
            const auto one = run( m, opt );
            opt.threads = 4;
            const auto four = run( m, opt );
            EXPECT_GT( one.count( issue_kind::self_intersection ), 0u );
            EXPECT_GT( one.count( issue_kind::duplicate_triangle ), 0u );
            EXPECT_EQ( one.error_count, four.error_count );
            ASSERT_EQ( one.issues.size(), four.issues.size() );
            for ( std::size_t i = 0; i < one.issues.size(); ++i )
            {
                EXPECT_EQ( one.issues[ i ].kind, four.issues[ i ].kind );
                EXPECT_EQ( one.issues[ i ].elements, four.issues[ i ].elements );
            }
        }

        TEST( ValidateSurface, SpheresAtManyResolutionsHaveNoFalsePositives )
        {
            for ( int rings = 3; rings <= 30; rings += 3 )
            {
                const auto r = run( test::uv_sphere_mesh( rings, 2 * rings + 1, 0.1 * rings ) );
                EXPECT_TRUE( r.is_valid() ) << "rings=" << rings;
            }
        }
    } // namespace
} // namespace tetramesh
