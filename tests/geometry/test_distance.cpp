#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <gtest/gtest.h>

#include <cmath>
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

        // Triangles whose corners are on a line but for rounding, which decides their normal.
        class AlmostStraightTriangles : public testing::Test
        {
        protected:
            struct triangle
            {
                point3d a, b, c, normal; // b is between a and c
            };

            triangle next()
            {
                for ( ;; )
                {
                    const point3d a = any(), d = geometry::scale( any(), 0.1 );
                    const int m = 1 + static_cast<int>( m_random() % 6 );
                    const int n = m + 1 + static_cast<int>( m_random() % 6 );
                    const triangle t{ a, geometry::add( a, geometry::scale( d, m ) ),
                                      geometry::add( a, geometry::scale( d, n ) ), {} };
                    if ( const auto normal = geometry::unit_vector( geometry::triangle_normal( t.a, t.b, t.c ) ) )
                        return { t.a, t.b, t.c, *normal };
                }
            }
            point3d any() { return { coordinate(), coordinate(), coordinate() }; }

        private:
            double coordinate() { return ( static_cast<int>( m_random() % 41 ) - 20 ) * 0.1; }
            std::mt19937 m_random{ 3 };
        };

        TEST_F( AlmostStraightTriangles, AreAsFarAsTheirLongestSide )
        {
            for ( int i = 0; i < 2000; ++i )
            {
                const auto [ a, b, c, normal ] = next();
                for ( const point3d& p : { any(), geometry::add( a, normal ), geometry::add( b, normal ) } )
                {
                    const double expected = std::sqrt( geometry::segment_distance2( p, a, c ) );
                    EXPECT_NEAR( std::sqrt( geometry::triangle_distance2( p, a, b, c ) ), expected, 1e-7 );
                    const point3d q = geometry::nearest_in_triangle( p, a, b, c );
                    EXPECT_NEAR( std::sqrt( geometry::point_distance2( p, q ) ), expected, 1e-7 );
                }
            }
        }

        TEST_F( AlmostStraightTriangles, AsFacesOfATetrahedron )
        {
            for ( int i = 0; i < 2000; ++i )
            {
                const auto [ a, b, c, normal ] = next();
                const point3d apex = any();
                for ( const point3d& p : { any(), geometry::add( b, normal ) } )
                    EXPECT_NEAR( std::sqrt( geometry::tetrahedron_distance2( p, { a, b, c, apex } ) ),
                                 std::sqrt( geometry::triangle_distance2( p, a, c, apex ) ), 1e-7 );
            }
        }

        TEST_F( AlmostStraightTriangles, NearATetrahedron )
        {
            for ( int i = 0; i < 4000; ++i )
            {
                const auto [ a, b, c, normal ] = next();
                const geometry::tetrahedron_corners t{ any(), any(), any(), any() };
                const double distance = 0.1 * ( i % 20 ) + 0.0123;
                EXPECT_EQ( geometry::within_distance( t, { a, b, c }, distance ),
                           geometry::within_distance( t, { a, c, c }, distance ) );
            }
        }
    } // namespace
} // namespace tetramesh
