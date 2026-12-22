#include "bigint.hpp"
#include "tetramesh/numeric/interval.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <random>
#include <utility>

namespace tetramesh::numeric
{
    namespace
    {
        using test::dyadic;
        using test::to_dyadic;

        int compare( const dyadic& a, const dyadic& b )
        {
            return ( a + dyadic{ -b.mant, b.exp } ).mant.sign();
        }

        bool contains( const interval& r, const dyadic& exact )
        {
            return compare( to_dyadic( r.lo ), exact ) <= 0 && compare( exact, to_dyadic( r.hi ) ) <= 0;
        }

        double random_value( std::mt19937_64& rng )
        {
            std::uniform_int_distribution<int> kind( 0, 9 );
            std::uniform_int_distribution<std::uint64_t> mant( 1ull << 52, ( 1ull << 53 ) - 1 );
            std::uniform_int_distribution<int> ex( -1070, 300 );
            std::bernoulli_distribution neg( 0.5 );
            const int k = kind( rng );
            double v = 0.0;
            if ( k == 0 )
            {
                v = 0.0;
            }
            else if ( k == 1 )
            {
                v = std::numeric_limits<double>::denorm_min() * static_cast<double>( mant( rng ) >> 40 );
            }
            else if ( k <= 3 )
            {
                v = static_cast<double>( static_cast<int>( mant( rng ) % 7 ) ); // exact results
            }
            else
            {
                v = std::ldexp( static_cast<double>( mant( rng ) ), ex( rng ) - 52 );
            }
            return neg( rng ) ? -v : v;
        }

        interval random_interval( std::mt19937_64& rng )
        {
            double a = random_value( rng ), b = random_value( rng );
            std::bernoulli_distribution degenerate( 0.4 );
            if ( degenerate( rng ) ) b = a;
            if ( a > b ) std::swap( a, b );
            return { a, b };
        }

        TEST( Interval, NextUpDown )
        {
            EXPECT_EQ( next_up( 0.0 ), std::numeric_limits<double>::denorm_min() );
            EXPECT_EQ( next_up( -0.0 ), std::numeric_limits<double>::denorm_min() );
            EXPECT_EQ( next_down( 0.0 ), -std::numeric_limits<double>::denorm_min() );
            EXPECT_EQ( next_up( 1.0 ), std::nextafter( 1.0, 2.0 ) );
            EXPECT_EQ( next_down( 1.0 ), std::nextafter( 1.0, 0.0 ) );
            EXPECT_EQ( next_up( -1.0 ), std::nextafter( -1.0, 0.0 ) );
            EXPECT_EQ( next_down( -std::numeric_limits<double>::denorm_min() ),
                       std::nextafter( -std::numeric_limits<double>::denorm_min(), -1.0 ) );
            EXPECT_EQ( next_up( std::numeric_limits<double>::max() ), std::numeric_limits<double>::infinity() );
            EXPECT_TRUE( std::isnan( next_up( std::numeric_limits<double>::quiet_NaN() ) ) );
        }

        // +, - and * have their extremes at the ends.
        TEST( Interval, OperationsEncloseExactResults )
        {
            std::mt19937_64 rng( 7 );
            for ( int it = 0; it < 20000; ++it )
            {
                const interval a = random_interval( rng ), b = random_interval( rng );
                const interval s = a + b, d = a - b, p = a * b, q = square( a );
                if ( !s.is_finite() || !d.is_finite() || !p.is_finite() || !q.is_finite() ) continue;
                for ( double x : { a.lo, a.hi } )
                {
                    for ( double y : { b.lo, b.hi } )
                    {
                        const dyadic dx = to_dyadic( x ), dy = to_dyadic( y );
                        ASSERT_TRUE( contains( s, dx + dy ) ) << x << " + " << y;
                        ASSERT_TRUE( contains( d, dx + dyadic{ -dy.mant, dy.exp } ) ) << x << " - " << y;
                        ASSERT_TRUE( contains( p, dx * dy ) ) << x << " * " << y;
                    }
                    ASSERT_TRUE( contains( q, to_dyadic( x ) * to_dyadic( x ) ) ) << x << "^2";
                }
                ASSERT_GE( q.lo, 0.0 );
                if ( a.lo <= 0.0 && a.hi >= 0.0 )
                {
                    ASSERT_EQ( q.lo, 0.0 ); // 0 is in the interval
                }
            }
        }

        TEST( Interval, ExactZerosAreNotWidened )
        {
            const interval z = interval::point( 0.0 );
            const interval x{ 1.5, 2.5 };
            EXPECT_EQ( ( z * x ).lo, 0.0 );
            EXPECT_EQ( ( z * x ).hi, 0.0 );
            const interval c = interval::point( 3.0 ) - interval::point( 3.0 );
            EXPECT_EQ( c.lo, 0.0 );
            EXPECT_EQ( c.hi, 0.0 );
            const interval r = interval::point( 0.1 ) * interval::point( 0.3 );
            EXPECT_LT( r.lo, r.hi );
        }

        TEST( Interval, NonFiniteIsUndecided )
        {
            constexpr double big = std::numeric_limits<double>::max();
            const interval o = interval::point( big ) * interval::point( big );
            EXPECT_FALSE( o.is_finite() );
            EXPECT_EQ( o.certain_sign(), 0 );
            const interval n = o - o; // inf - inf
            EXPECT_EQ( n.certain_sign(), 0 );
            const interval m = o * interval::point( 0.0 ); // inf * 0
            EXPECT_EQ( m.certain_sign(), 0 );
            constexpr double nan = std::numeric_limits<double>::quiet_NaN();
            EXPECT_EQ( square( interval{ nan, 1.0 } ).certain_sign(), 0 );
            EXPECT_EQ( square( interval{ 1.0, nan } ).certain_sign(), 0 );
        }
    } // namespace
} // namespace tetramesh::numeric
