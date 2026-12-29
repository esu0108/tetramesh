#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/uncertain_predicates.hpp"
#include "tetramesh/surface/coplanar.hpp"
#include "tetramesh/surface/find_planes.hpp"

#include <gtest/gtest.h>

#include <array>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

namespace tetramesh::geometry
{
    namespace
    {
        constexpr double noise = 1e-13;
        constexpr double rounding = 1e-15; // of coordinates up to 2, at most

        // A square with corner 2 slightly above its plane, and two points off the plane.
        const std::vector<point3d> points{ { 0, 0, 0 }, { 1, 0, 0 },     { 1, 1, noise },
                                           { 0, 1, 0 }, { 0.5, 0.5, 1 }, { 0.5, 0.5, -1 } };
        const std::vector<index_t> square{ 0, 1, 2, 0, 2, 3 };

        point_store with_planes()
        {
            const std::vector<common_plane> planes{ { { 0, 1, 2, 3 }, noise, { 0, 1 } } };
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

        TEST( CommonPlanes, AddedPointsAreAsUncertainAsTheirVertices )
        {
            point_store s = with_planes();
            EXPECT_EQ( s.uncertainty( 0 ), noise );
            EXPECT_EQ( s.uncertainty( 4 ), 0 );
            EXPECT_EQ( s.uncertainty( invalid_index ), 0 );
            const std::array<std::size_t, 1> four{ 4 }, one{ 1 };
            point_block block = s.reserve_blocks( four, one, one )[ 0 ];
            const std::array<index_t, 2> interior{ s.add_explicit( { 0.5, 0.5, 0.1 } ),
                                                   s.add_explicit_in( block, { 0.5, 0.5, 0.2 } ) };
            const std::array<index_t, 4> on_input{
                s.add_implicit( 4, 0, 0.5 ), s.add_facet_point( 4, 5, 0, 0.25, 0.25 ),
                s.add_implicit_in( block, 4, 0, 0.5 ), s.add_facet_point_in( block, 4, 5, 0, 0.25, 0.25 ) };
            const index_t off = s.add_implicit( 4, 5, 0.25 );
            const std::vector<index_t> renamed = s.compact(); // One point of the block was not used.
            EXPECT_NE( renamed[ off ], off );
            for ( const index_t v : interior ) EXPECT_EQ( s.uncertainty( renamed[ v ] ), 0 );
            for ( const index_t v : on_input ) EXPECT_EQ( s.uncertainty( renamed[ v ] ), noise );
            EXPECT_EQ( s.uncertainty( renamed[ off ] ), 0 );
            EXPECT_FALSE( s.any_uncertain( std::array{ renamed[ off ], renamed[ interior[ 0 ] ], invalid_index } ) );
            EXPECT_TRUE( s.any_uncertain( std::array{ renamed[ off ], renamed[ on_input[ 0 ] ] } ) );
        }

        TEST( CommonPlanes, OnlyTrianglesOfOnePlaneAreGrouped )
        {
            // Triangle 0 belongs to one plane, but its vertices also lie in the other one, which
            // has the triangles at two of its sides.
            const std::vector<point3d> p{ { 0, 0, 0 }, { 1, 0, 0 },  { 0, 1, 0 },
                                          { -1, 1, 0 }, { 1, -1, 0 }, { 1, 1, noise } };
            const std::vector<index_t> triangles{ 0, 1, 2, 0, 2, 3, 0, 4, 1, 1, 5, 2 };
            const std::vector<common_plane> planes{ { { 0, 1, 2, 5 }, noise, { 0, 3 } },
                                                    { { 0, 1, 2, 3, 4 }, 0, { 1, 2 } } };
            const point_store s( p, std::make_shared<const common_planes>( p.size(), planes ) );
            EXPECT_TRUE( share_plane( s, 0, 1, 2, 3 ) );
            std::size_t count = 0;
            const std::vector<index_t> groups = surface::coplanar_groups( s, triangles, {}, count );
            EXPECT_EQ( groups, ( std::vector<index_t>{ 0, 1, 2, 0 } ) );
            EXPECT_EQ( count, 3u );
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

        // A square on the left of a fold, one on the right, and a strip of the right one so narrow that
        // it is within the tolerance of the left one, too.
        TEST( CommonPlanes, TrianglesBelongToTheNearestPlane )
        {
            const double strip = 1e-8;
            const std::vector<point3d> p{ { -2, 0, 0 }, { 0, 0, 0 },         { 0, 1, 0 },         { -2, 1, 0 },
                                          { 1, 0, 1 },  { 1, 1, 1 + 1e-12 }, { strip, 0, strip }, { strip, 1, strip } };
            const std::vector<index_t> triangles{ 0, 1, 2, 0, 2, 3, 1, 6, 7, 1, 7, 2, 6, 4, 5, 6, 5, 7 };
            const auto planes = surface::find_planes( point_store( p ), triangles, 3e-7 );
            ASSERT_NE( planes, nullptr );
            EXPECT_TRUE( planes->in_same_plane( 0, 1 ) );
            EXPECT_FALSE( planes->in_same_plane( 1, 2 ) );
            for ( const index_t t : { 2u, 3u, 5u } ) EXPECT_TRUE( planes->in_same_plane( 4, t ) ) << t;
            EXPECT_LT( planes->largest_error(), 1e-11 );
        }

        // Two flat faces with a fold at x = 8. The first plane found takes the narrow strip beside the
        // fold, too, and is tilted by it. The strip is only closer to its own plane once that is undone.
        TEST( CommonPlanes, TrianglesBeyondAFoldDoNotTiltAPlane )
        {
            std::vector<point3d> p;
            for ( const double x : { 0.0, 7.0, 8.0, 8.2, 15.2 } )
                for ( const double y : { 0.0, 1.0 } ) p.push_back( { x, y, 2e-7 * std::max( x - 8, 0.0 ) } );
            std::vector<index_t> triangles;
            for ( index_t a = 0; a < 8; a += 2 )
                triangles.insert( triangles.end(), { a, a + 2, a + 3, a, a + 3, a + 1 } );
            const auto planes = surface::find_planes( point_store( p ), triangles, 3e-7 );
            ASSERT_NE( planes, nullptr );
            for ( index_t t = 0; t < 8; ++t ) EXPECT_TRUE( planes->in_same_plane( t < 4 ? 0 : 7, t ) ) << t;
            EXPECT_LT( planes->largest_error(), 1e-14 );
        }

        TEST( CommonPlanes, ExactlyFlatFacesHaveOnlyTheErrorOfRounding )
        {
            // A tilted plane x + y + z = 1, where rounding makes the measured distances not all 0.
            std::vector<point3d> p = points;
            p.insert( p.end(), { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0.75, 0.75, -0.5 } } );
            std::vector<index_t> triangles = square;
            triangles.insert( triangles.end(), { 6, 7, 8, 7, 6, 9 } );
            const auto planes = surface::find_planes( point_store( p ), triangles, 1e-12 );
            ASSERT_NE( planes, nullptr ); // for the square
            for ( const index_t v : { 0u, 1u, 2u, 3u } ) EXPECT_GT( planes->error( v ), rounding );
            for ( const index_t v : { 6u, 7u, 8u, 9u } )
            {
                EXPECT_EQ( planes->at( v ).size(), 1u );
                EXPECT_GT( planes->error( v ), 0 );
                EXPECT_LT( planes->error( v ), rounding );
            }
        }

        // Four of the corners of a tilted rectangle and a point near its plane, all on one sphere up
        // to rounding. In double, the determinant is ten times as large as the errors allow.
        TEST( CommonPlanes, RoundingOfTheDeterminantDoesNotDecide )
        {
            const std::vector<point3d> p{ { 0.060969747887122012, 0.0034975883135184849, 0.062304628388025265 },
                                          { -0.060969747887121992, -0.0034975883135184987, -0.062304628388025272 },
                                          { 0.049914354380771506, 0.013053249568503837, 0.070353250830740677 },
                                          { 0.055792864958258921, 0.0085128479765571724, 0.066528923327207917 },
                                          { -0.055792864958258928, -0.0085128479765571863, -0.066528923327207903 } };
            std::vector<common_plane> planes; // one for each point
            for ( index_t v = 0; v < p.size(); ++v ) planes.push_back( { { v }, 0, {} } );
            const point_store s( p, std::make_shared<const common_planes>( p.size(), planes, 5e-17 ) );
            EXPECT_EQ( orient3d( s, 0, 1, 3, 4 ), sign::zero );
            EXPECT_EQ( insphere( s, 0, 1, 2, 3, 4 ), sign::zero );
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
