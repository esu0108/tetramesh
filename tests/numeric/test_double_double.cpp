#include "tetramesh/numeric/double_double.hpp"
#include "tetramesh/numeric/expansion.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <random>

namespace tetramesh::numeric
{
    namespace
    {
        // a b - c d + e f of differences, where most digits cancel.
        template <typename T>
        T value( const double ( &x )[ 7 ] )
        {
            const auto d = [ & ]( int i )
            {
                return T::difference( x[ i ], x[ 6 ] );
            };
            return d( 0 ) * d( 1 ) - d( 2 ) * d( 3 ) + ( d( 4 ) * d( 5 ) ).scaled( 0.1 );
        }

        TEST( DoubleDouble, HasAbout32Digits )
        {
            std::mt19937_64 random( 1 );
            std::uniform_real_distribution<double> u( -1, 1 );
            for ( int i = 0; i < 2000; ++i )
            {
                const double a = u( random ), b = u( random ), tiny = u( random ) * 1e-14;
                const double x[ 7 ]{ a, b, b + tiny, a, tiny, 1 + a, u( random ) };
                const double exact = value<expansion>( x ).estimate();
                EXPECT_LE( std::abs( value<double_double>( x ).estimate() - exact ), 1e-30 + 1e-15 * std::abs( exact ) );
            }
        }
    } // namespace
} // namespace tetramesh::numeric
