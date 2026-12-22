#include "bigint.hpp"
#include "tetramesh/numeric/eft.hpp"
#include "tetramesh/numeric/expansion.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <utility>

namespace tetramesh::numeric
{
    namespace
    {
        using test::dyadic;
        using test::exactly_equal;
        using test::to_dyadic;

        // With a binary exponent in [ emin, emax ].
        double random_double( std::mt19937_64& rng, int emin, int emax )
        {
            std::uniform_int_distribution<std::uint64_t> mant( 1ull << 52, ( 1ull << 53 ) - 1 );
            std::uniform_int_distribution<int> ex( emin, emax );
            std::bernoulli_distribution neg( 0.5 );
            const double v = std::ldexp( static_cast<double>( mant( rng ) ), ex( rng ) - 52 );
            return neg( rng ) ? -v : v;
        }

        // a * b = 1 - 2^-60 rounds to 1; a fused multiply-add gives -2^-60.
        TEST( EFT, ContractionCanaryLibrary )
        {
            volatile double a = 1.0 + 0x1p-30;
            volatile double b = 1.0 - 0x1p-30;
            volatile double c = 1.0;
            EXPECT_EQ( contraction_canary( a, b, c ), 0.0 ) << "FMA contraction detected in library code";
        }

        TEST( EFT, ContractionCanaryTestCode )
        {
            volatile double a = 1.0 + 0x1p-30;
            volatile double b = 1.0 - 0x1p-30;
            volatile double c = 1.0;
            const double x = a, y = b, z = c;
            EXPECT_EQ( x * y - z, 0.0 ) << "FMA contraction detected in test code";
        }

        TEST( EFT, TwoSumIsExact )
        {
            std::mt19937_64 rng( 1 );
            for ( int i = 0; i < 20000; ++i )
            {
                const double a = random_double( rng, -60, 60 );
                const double b = random_double( rng, -60, 60 );
                double x, y;
                two_sum( a, b, x, y );
                ASSERT_EQ( x, a + b );
                ASSERT_TRUE( exactly_equal( to_dyadic( a ) + to_dyadic( b ), to_dyadic( x ) + to_dyadic( y ) ) );
            }
        }

        TEST( EFT, FastTwoSumIsExactWhenOrdered )
        {
            std::mt19937_64 rng( 4 );
            for ( int i = 0; i < 20000; ++i )
            {
                double a = random_double( rng, -60, 60 );
                double b = random_double( rng, -60, 60 );
                if ( std::fabs( a ) < std::fabs( b ) ) std::swap( a, b );
                double x, y;
                fast_two_sum( a, b, x, y );
                ASSERT_TRUE( exactly_equal( to_dyadic( a ) + to_dyadic( b ), to_dyadic( x ) + to_dyadic( y ) ) );
            }
        }

        TEST( EFT, TwoDiffIsExact )
        {
            std::mt19937_64 rng( 2 );
            for ( int i = 0; i < 20000; ++i )
            {
                const double a = random_double( rng, -60, 60 );
                const double b = random_double( rng, -60, 60 );
                double x, y;
                two_diff( a, b, x, y );
                const dyadic minus_b{ -to_dyadic( b ).mant, to_dyadic( b ).exp };
                ASSERT_TRUE( exactly_equal( to_dyadic( a ) + minus_b, to_dyadic( x ) + to_dyadic( y ) ) );
            }
        }

        TEST( EFT, TwoProductIsExact )
        {
            std::mt19937_64 rng( 3 );
            for ( int i = 0; i < 20000; ++i )
            {
                const double a = random_double( rng, -400, 400 );
                const double b = random_double( rng, -400, 400 );
                double x, y;
                two_product( a, b, x, y );
                ASSERT_EQ( x, a * b );
                ASSERT_TRUE( exactly_equal( to_dyadic( a ) * to_dyadic( b ), to_dyadic( x ) + to_dyadic( y ) ) )
                    << a << " * " << b;
            }
        }

        TEST( EFT, TwoProductEdgeValues )
        {
            const double values[] = { 1.0,       -1.0, 0x1.fffffffffffffp0, 0x1p-140, 0x1p140, 0x1.0000000000001p0, 3.0,
                                      1.0 / 3.0, 0.1 };
            for ( double a : values )
            {
                for ( double b : values )
                {
                    double x, y;
                    two_product( a, b, x, y );
                    ASSERT_TRUE( exactly_equal( to_dyadic( a ) * to_dyadic( b ), to_dyadic( x ) + to_dyadic( y ) ) );
                }
            }
        }
    } // namespace
} // namespace tetramesh::numeric
