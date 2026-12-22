#include "bigint.hpp"
#include "tetramesh/numeric/expansion.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <random>

namespace tetramesh::numeric
{
    namespace
    {
        using test::dyadic;
        using test::exactly_equal;
        using test::to_dyadic;

        dyadic value_of( const expansion& e )
        {
            dyadic sum;
            for ( double c : e.components() ) sum = sum + to_dyadic( c );
            return sum;
        }

        dyadic neg( const dyadic& d )
        {
            return { -d.mant, d.exp };
        }

        // No zeros, and increasing magnitudes.
        void expect_invariants( const expansion& e )
        {
            const auto c = e.components();
            for ( std::size_t i = 0; i < c.size(); ++i )
            {
                ASSERT_NE( c[ i ], 0.0 );
                if ( i + 1 < c.size() )
                {
                    ASSERT_LT( std::fabs( c[ i ] ), std::fabs( c[ i + 1 ] ) );
                }
            }
            ASSERT_EQ( e.sign(), value_of( e ).mant.sign() );
        }

        double random_double( std::mt19937_64& rng, int emin, int emax )
        {
            std::uniform_int_distribution<std::uint64_t> mant( 1ull << 52, ( 1ull << 53 ) - 1 );
            std::uniform_int_distribution<int> ex( emin, emax );
            std::bernoulli_distribution n( 0.5 );
            const double v = std::ldexp( static_cast<double>( mant( rng ) ), ex( rng ) - 52 );
            return n( rng ) ? -v : v;
        }

        TEST( Expansion, ZeroIsEmpty )
        {
            EXPECT_TRUE( expansion( 0.0 ).is_zero() );
            EXPECT_EQ( expansion( 0.0 ).sign(), 0 );
            EXPECT_TRUE( expansion::difference( 1.5, 1.5 ).is_zero() );
            EXPECT_TRUE( ( expansion( 3.0 ) - expansion( 3.0 ) ).is_zero() );
            EXPECT_TRUE( ( expansion( 3.0 ) * expansion( 0.0 ) ).is_zero() );
        }

        TEST( Expansion, CancellationKeepsTinyResidual )
        {
            // 2^-80
            const expansion one_plus = expansion( 1.0 ) + expansion( 0x1p-80 );
            const expansion r = one_plus - expansion( 1.0 );
            expect_invariants( r );
            ASSERT_EQ( r.components().size(), 1u );
            EXPECT_EQ( r.components()[ 0 ], 0x1p-80 );
        }

        TEST( Expansion, RandomArithmeticMatchesReference )
        {
            std::mt19937_64 rng( 7 );
            for ( int iter = 0; iter < 400; ++iter )
            {
                expansion e( random_double( rng, -30, 30 ) );
                dyadic ref = value_of( e );
                for ( int step = 0; step < 8; ++step )
                {
                    const double a = random_double( rng, -30, 30 );
                    const double b = random_double( rng, -30, 30 );
                    switch ( rng() % 4 )
                    {
                    case 0:
                        e = e + expansion::product( a, b );
                        ref = ref + to_dyadic( a ) * to_dyadic( b );
                        break;
                    case 1:
                        e = e - expansion::difference( a, b );
                        ref = ref + neg( to_dyadic( a ) + neg( to_dyadic( b ) ) );
                        break;
                    case 2:
                        e = e * expansion::difference( a, b );
                        ref = ref * ( to_dyadic( a ) + neg( to_dyadic( b ) ) );
                        break;
                    default:
                        e = e.scaled( a );
                        ref = ref * to_dyadic( a );
                        break;
                    }
                    expect_invariants( e );
                    ASSERT_TRUE( exactly_equal( value_of( e ), ref ) ) << "iter " << iter << " step " << step;
                }
            }
        }

        TEST( Expansion, ProductOfLongExpansions )
        {
            const expansion x = expansion( 1.0 ) + expansion( 0x1p-60 ) + expansion( 0x1p-120 );
            const expansion sq = x * x;
            expect_invariants( sq );
            const dyadic xr = to_dyadic( 1.0 ) + to_dyadic( 0x1p-60 ) + to_dyadic( 0x1p-120 );
            EXPECT_TRUE( exactly_equal( value_of( sq ), xr * xr ) );
        }

        TEST( Expansion, CompressKeepsValueAndShortens )
        {
            std::mt19937_64 rng( 11 );
            std::size_t total_before = 0, total_after = 0;
            for ( int it = 0; it < 3000; ++it )
            {
                // Long expansions.
                expansion e;
                for ( int k = 0; k < 6; ++k )
                {
                    e = e + expansion::product( random_double( rng, -60, 60 ), random_double( rng, -60, 60 ) );
                }
                if ( it % 5 == 0 ) e = e - e.compressed(); // exactly zero
                const expansion c = e.compressed();
                expect_invariants( c );
                ASSERT_TRUE( exactly_equal( value_of( c ), value_of( e ) ) );
                ASSERT_LE( c.components().size(), e.components().size() );
                total_before += e.components().size();
                total_after += c.components().size();
            }
            EXPECT_LT( total_after, total_before );
        }
    } // namespace
} // namespace tetramesh::numeric
