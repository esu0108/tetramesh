#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/refine/capsule_set.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <random>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        TEST( CapsuleSet, MatchesTheSearchOfAll )
        {
            std::mt19937_64 rng( 5 );
            const auto random = [ & ]
            {
                return static_cast<double>( rng() >> 11 ) * 0x1p-53;
            };
            std::vector<capsule_set::capsule> capsules;
            for ( std::size_t i = 0; i < 300; ++i )
            {
                const geometry::point3d a{ random(), random(), random() };
                const geometry::point3d b{ a[ 0 ] + 0.2 * random(), a[ 1 ] + 0.2 * random(), a[ 2 ] };
                capsules.push_back( { a, i % 3 == 0 ? a : b, i % 50 == 0 ? 0.3 : 0.05 * random() } );
            }
            const capsule_set set( capsules );
            std::size_t inside = 0;
            for ( std::size_t i = 0; i < 2000; ++i )
            {
                const geometry::point3d p{ 1.2 * random(), 1.2 * random(), 1.2 * random() };
                double radius = 0;
                for ( const auto& c : capsules )
                    if ( geometry::segment_distance2( p, c.a, c.b ) < c.radius * c.radius )
                        radius = std::max( radius, c.radius );
                EXPECT_EQ( set.largest_radius( p ), radius );
                EXPECT_EQ( set.contains( p ), radius > 0 );
                inside += radius > 0 ? 1 : 0;
            }
            EXPECT_GT( inside, 200u );
            EXPECT_LT( inside, 1800u );
        }

        TEST( CapsuleSet, Empty )
        {
            const capsule_set set;
            EXPECT_TRUE( set.empty() );
            EXPECT_FALSE( set.contains( { 0, 0, 0 } ) );
            EXPECT_EQ( set.largest_radius( { 0, 0, 0 } ), 0 );
        }
    } // namespace
} // namespace tetramesh::refine
