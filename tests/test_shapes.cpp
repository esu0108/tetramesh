// The test shapes must be the same on every platform: the meshes depend on the last bit
// of the input.

#include "support/det_math.hpp"
#include "support/meshes.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <numbers>

namespace tetramesh::test
{
    namespace
    {
        std::uint64_t fingerprint( const mesh& m )
        {
            std::uint64_t h = 1469598103934665603ull;
            for ( const double c : m.coords )
            {
                std::uint64_t b = 0;
                const double z = c == 0 ? 0.0 : c; // -0 and +0 alike
                std::memcpy( &b, &z, sizeof b );
                h = ( h ^ b ) * 1099511628211ull;
            }
            for ( const index_t v : m.tris ) h = ( h ^ v ) * 1099511628211ull;
            return h;
        }

        TEST( TestShapes, SinCosTurnsIsAccurateAndExactAtQuarterTurns )
        {
            for ( int n = 1; n <= 200; ++n )
                for ( int j = -n; j <= 2 * n; ++j )
                {
                    const double t = static_cast<double>( j ) / n;
                    const auto [ s, c ] = sin_cos_turns( t );
                    const double a = 2.0 * std::numbers::pi * t;
                    EXPECT_NEAR( s, std::sin( a ), 1e-14 ) << j << "/" << n;
                    EXPECT_NEAR( c, std::cos( a ), 1e-14 ) << j << "/" << n;
                }
            for ( int q = -4; q <= 4; ++q )
            {
                const auto [ s, c ] = sin_cos_turns( 0.25 * q );
                const int k = ( ( q % 4 ) + 4 ) % 4;
                EXPECT_EQ( s, k == 1 ? 1.0 : k == 3 ? -1.0 : 0.0 ) << q;
                EXPECT_EQ( c, k == 0 ? 1.0 : k == 2 ? -1.0 : 0.0 ) << q;
            }
        }

        TEST( TestShapes, CoordinatesAreTheSameOnEveryPlatform )
        {
            EXPECT_EQ( fingerprint( uv_sphere_mesh( 20, 40 ) ), 0x61b4e9b7b74294e5ull );
            EXPECT_EQ( fingerprint( ellipsoid_mesh( 20, 40, 2.0, 1.0, 0.3 ) ), 0xee84b964e0a44cffull );
            EXPECT_EQ( fingerprint( cylinder_mesh( 24, 1.0, 2.0 ) ), 0xcc41308d324940b7ull );
            EXPECT_EQ( fingerprint( star_prism_mesh( 200 ) ), 0xc4426c6490de0b8bull );
            EXPECT_EQ( fingerprint( needle_cone_mesh() ), 0x61d949b792217524ull );
            EXPECT_EQ( fingerprint( stacked_slabs_mesh( 73, 8 ) ), 0x541ec826e6a17cb3ull );
        }
    } // namespace
} // namespace tetramesh::test
