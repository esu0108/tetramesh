#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/uncertain_predicates.hpp"
#include "tetramesh/surface/find_planes.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <memory>
#include <vector>

namespace tetramesh::geometry
{
    namespace
    {
        constexpr double noise = 1e-13;

        // A square with corner 2 slightly above its plane, and two points off the plane.
        const std::vector<point3d> points{ { 0, 0, 0 }, { 1, 0, 0 },     { 1, 1, noise },
                                           { 0, 1, 0 }, { 0.5, 0.5, 1 }, { 0.5, 0.5, -1 } };
        const std::vector<index_t> square{ 0, 1, 2, 0, 2, 3 };

        point_store with_planes()
        {
            const std::vector<common_plane> planes{ { { 0, 1, 2, 3 }, noise } };
            return point_store( points, std::make_shared<const common_planes>( points.size(), planes ) );
        }

        TEST( CommonPlanes, PointsOfAPlaneAreCoplanar )
        {
            EXPECT_NE( orient3d( point_store( points ), 0, 1, 2, 3 ), sign::zero );
            point_store s = with_planes();
            EXPECT_EQ( orient3d( s, 0, 1, 2, 3 ), sign::zero );
            EXPECT_EQ( orient3d( s, 0, 1, 2, 4 ), sign::positive );
            EXPECT_EQ( orient3d( s, 0, 1, 2, 5 ), sign::negative );
            // Points on its segments and triangles, but no other ones.
            const index_t on_segment = s.add_implicit( 1, 2, 0.5 );
            const index_t in_triangle = s.add_facet_point( 0, 2, 3, 0.25, 0.25 );
            const index_t above = s.add_implicit( 2, 4, 0.5 );
            EXPECT_TRUE( share_plane( s, 0, 3, on_segment, in_triangle ) );
            EXPECT_EQ( orient3d( s, 0, 3, on_segment, in_triangle ), sign::zero );
            EXPECT_FALSE( share_plane( s, 0, 3, on_segment, above ) );
        }

        TEST( CommonPlanes, SpheresAgreeOnBothSidesOfAPlane )
        {
            // Points 0 to 3 are on a circle: the sphere of a tetrahedron above and that of
            // one below have to decide the same about point 3.
            const point_store s = with_planes();
            EXPECT_EQ( insphere( s, 0, 1, 2, 4, 3 ), sign::zero );
            EXPECT_EQ( insphere( s, 0, 2, 1, 5, 3 ), sign::zero );
            point_store inside = with_planes();
            const index_t p = inside.add_facet_point( 0, 2, 3, 0.25, 0.25 );
            EXPECT_EQ( insphere( inside, 0, 1, 2, 4, p ), sign::positive );
            EXPECT_EQ( insphere( inside, 0, 2, 1, 5, p ), sign::positive );
        }

        TEST( CommonPlanes, AreFoundWithinTheTolerance )
        {
            const point_store s( points );
            const auto planes = surface::find_planes( s, square, 1e-12 );
            ASSERT_NE( planes, nullptr );
            for ( const index_t v : { 0u, 1u, 2u, 3u } ) EXPECT_EQ( planes->at( v ).size(), 1u );
            EXPECT_TRUE( planes->at( 4 ).empty() );
            const auto none = surface::find_planes( s, square, 1e-14 );
            EXPECT_EQ( none, nullptr );
        }

        TEST( CommonPlanes, ASignIsZeroOnlyIfTheErrorsCanChangeIt )
        {
            point_store s = with_planes();
            const index_t close = s.add_explicit( { 0.5, 0.5, noise } );
            const index_t clearly_above = s.add_explicit( { 0.5, 0.5, 10 * noise } );
            EXPECT_EQ( orient3d( s, 0, 1, 3, close ), sign::zero );
            EXPECT_EQ( orient3d( s, 0, 1, 3, clearly_above ), sign::positive );
            // Points without a plane are exact.
            const index_t a = s.add_explicit( { 0, 0, 2 } ), b = s.add_explicit( { 1, 0, 2 } ),
                          c = s.add_explicit( { 0, 1, 2 } ), d = s.add_explicit( { 0.5, 0.5, 2 + noise / 10 } );
            EXPECT_EQ( orient3d( s, a, b, c, d ), sign::positive );
        }

        TEST( CommonPlanes, ErrorsAreMeasuredAndNotSetByTheTolerance )
        {
            // The triangle at the side 12 of the square ends slightly above its plane.
            std::vector<point3d> p = points;
            p.push_back( { 2, 0.5, 2e-11 } );
            std::vector<index_t> triangles = square;
            triangles.insert( triangles.end(), { 1, 6, 2 } );
            const point_store s( p );
            for ( const double tolerance : { 1e-12, 1e-11 } )
            {
                const auto planes = surface::find_planes( s, triangles, tolerance );
                ASSERT_NE( planes, nullptr );
                for ( const index_t v : { 0u, 1u, 2u, 3u } )
                {
                    EXPECT_GT( planes->error( v ), noise / 10 );
                    EXPECT_LT( planes->error( v ), noise );
                }
                EXPECT_EQ( planes->error( 4 ), 0 );
                EXPECT_EQ( planes->error( 6 ), 0 ); // a face of its own
                EXPECT_LT( planes->largest_error(), noise );
            }
        }

        TEST( CommonPlanes, ExactlyFlatFacesHaveNoError )
        {
            // A tilted plane x + y + z = 1, where rounding makes the measured distances not all 0.
            std::vector<point3d> p = points;
            p.insert( p.end(), { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0.75, 0.75, -0.5 } } );
            std::vector<index_t> triangles = square;
            triangles.insert( triangles.end(), { 6, 7, 8, 7, 6, 9 } );
            const auto planes = surface::find_planes( point_store( p ), triangles, 1e-12 );
            ASSERT_NE( planes, nullptr ); // for the square
            for ( const index_t v : { 0u, 1u, 2u, 3u } ) EXPECT_GT( planes->error( v ), 0 );
            for ( const index_t v : { 6u, 7u, 8u, 9u } )
            {
                EXPECT_EQ( planes->at( v ).size(), 1u );
                EXPECT_EQ( planes->error( v ), 0 );
            }
        }

        TEST( CommonPlanes, AreNotNeededForExactlyFlatFaces )
        {
            std::vector<point3d> flat = points;
            flat[ 2 ][ 2 ] = 0;
            EXPECT_EQ( surface::find_planes( point_store( flat ), square, 1e-12 ), nullptr );
        }

        TEST( CommonPlanes, FitTheWholeFaceAndNotOneTriangle )
        {
            // A fan of thin triangles around a circle, with an error of up to 1e-7.
            std::vector<point3d> circle;
            std::vector<index_t> fan;
            const index_t n = 64;
            for ( index_t i = 0; i < n; ++i )
            {
                const double a = 2 * 3.14159265358979 * i / n;
                circle.push_back( { std::cos( a ), std::sin( a ), ( i * 37 % 11 - 5.0 ) * 2e-8 } );
            }
            for ( index_t i = 1; i + 1 < n; ++i ) fan.insert( fan.end(), { 0, i, i + 1 } );
            const auto planes = surface::find_planes( point_store( circle ), fan, 3e-7 );
            ASSERT_NE( planes, nullptr );
            for ( index_t v = 0; v < n; ++v )
            {
                ASSERT_EQ( planes->at( v ).size(), 1u ) << v;
                EXPECT_EQ( planes->at( v )[ 0 ], 0u );
            }
        }
    } // namespace
} // namespace tetramesh::geometry
