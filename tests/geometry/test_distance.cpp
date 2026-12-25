#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <random>

namespace tetramesh
{
    namespace
    {
        using geometry::point3d;

        TEST( Distance, NearestPointOfATriangle )
        {
            const point3d a{ 0, 0, 0 }, b{ 2, 0, 0 }, c{ 0, 2, 0 };
            const auto expect_nearest = [ & ]( const point3d& p, const point3d& expected )
            {
                const point3d q = geometry::nearest_in_triangle( p, a, b, c );
                for ( std::size_t k = 0; k < 3; ++k ) EXPECT_NEAR( q[ k ], expected[ k ], 1e-15 );
            };
            expect_nearest( { 0.5, 0.5, 3 }, { 0.5, 0.5, 0 } );
            expect_nearest( { 1, -1, 1 }, { 1, 0, 0 } );
            expect_nearest( { 2, 2, 1 }, { 1, 1, 0 } );
            expect_nearest( { -1, 0.5, -1 }, { 0, 0.5, 0 } );
            expect_nearest( { 5, -1, 0 }, b );
        }

        TEST( Distance, NearestPointHasTheDistance )
        {
            std::mt19937 random( 5 );
            std::uniform_int_distribution<int> step( -64, 64 );
            const auto any = [ & ]
            {
                return point3d{ step( random ) / 64.0, step( random ) / 64.0, step( random ) / 64.0 };
            };
            // The coordinates are exact, so that some triangles are segments.
            for ( int i = 0; i < 2000; ++i )
            {
                const point3d p = any(), a = any(), b = any();
                const point3d c = i % 4 == 0 ? geometry::add( a, geometry::sub( a, b ) ) : any();
                const point3d q = geometry::nearest_in_triangle( p, a, b, c );
                EXPECT_NEAR( geometry::point_distance2( p, q ), geometry::triangle_distance2( p, a, b, c ), 1e-9 );
                EXPECT_NEAR( geometry::triangle_distance2( q, a, b, c ), 0, 1e-9 );
            }
        }
    } // namespace
} // namespace tetramesh
