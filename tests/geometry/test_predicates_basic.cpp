#include "predicate_test_util.hpp"

namespace tetramesh::geometry
{
    namespace
    {
        using namespace testutil;

        const point3d O{ 0, 0, 0 }, X{ 1, 0, 0 }, Y{ 0, 1, 0 }, Z{ 0, 0, 1 };

        TEST( Orient2d, CounterClockwiseIsPositive )
        {
            EXPECT_EQ( check_orient2d( { 0, 0 }, { 1, 0 }, { 0, 1 } ), 1 );
            EXPECT_EQ( check_orient2d( { 0, 0 }, { 0, 1 }, { 1, 0 } ), -1 );
            EXPECT_EQ( check_orient2d( { 0, 0 }, { 1, 1 }, { 2, 2 } ), 0 );
        }

        TEST( Orient3d, PositiveTetrahedronConvention )
        {
            // The identity matrix.
            EXPECT_EQ( check_orient3d( O, X, Y, Z ), 1 );
            EXPECT_EQ( check_orient3d( O, Y, X, Z ), -1 );
            EXPECT_EQ( check_orient3d( O, X, Y, point3d{ 0, 0, -1 } ), -1 );
            EXPECT_EQ( check_orient3d( O, X, Y, point3d{ 0.3, 0.7, 0 } ), 0 );
        }

        TEST( Orient3d, EvenPermutationsPreserveSignOddFlip )
        {
            const point3d p[ 4 ] = { { 0.1, 0.2, 0.3 }, { 1.7, -0.2, 0.4 }, { 0.3, 2.1, -0.5 }, { 0.5, 0.4, 1.9 } };
            const int s = check_orient3d( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
            ASSERT_NE( s, 0 );
            EXPECT_EQ( check_orient3d( p[ 1 ], p[ 2 ], p[ 0 ], p[ 3 ] ), s );  // even
            EXPECT_EQ( check_orient3d( p[ 1 ], p[ 0 ], p[ 3 ], p[ 2 ] ), s );  // even
            EXPECT_EQ( check_orient3d( p[ 1 ], p[ 0 ], p[ 2 ], p[ 3 ] ), -s ); // odd
            EXPECT_EQ( check_orient3d( p[ 0 ], p[ 1 ], p[ 3 ], p[ 2 ] ), -s ); // odd
        }

        TEST( Incircle, InsideOutsideOn )
        {
            const point2d a{ 0, 0 }, b{ 1, 0 }, c{ 0, 1 }; // circumcenter (0.5, 0.5)
            EXPECT_EQ( check_incircle( a, b, c, { 0.5, 0.5 } ), 1 );
            EXPECT_EQ( check_incircle( a, b, c, { 2, 2 } ), -1 );
            EXPECT_EQ( check_incircle( a, b, c, { 1, 1 } ), 0 );
            // Clockwise.
            EXPECT_EQ( check_incircle( a, c, b, { 0.5, 0.5 } ), -1 );
        }

        TEST( Insphere, InsideOutsideOn )
        {
            // circumcenter (0.5, 0.5, 0.5)
            ASSERT_EQ( check_orient3d( O, X, Y, Z ), 1 );
            EXPECT_EQ( check_insphere( O, X, Y, Z, { 0.25, 0.25, 0.25 } ), 1 );
            EXPECT_EQ( check_insphere( O, X, Y, Z, { 0.5, 0.5, 0.5 } ), 1 );
            EXPECT_EQ( check_insphere( O, X, Y, Z, { 3, 3, 3 } ), -1 );
            EXPECT_EQ( check_insphere( O, X, Y, Z, { 1, 1, 1 } ), 0 ); // opposite corner of the cube
            // Negatively oriented.
            EXPECT_EQ( check_insphere( O, Y, X, Z, { 0.25, 0.25, 0.25 } ), -1 );
        }

        TEST( Insphere, AntisymmetricInFirstFourArguments )
        {
            const point3d p[ 5 ] = {
                { 0.1, 0.2, 0.3 }, { 1.7, -0.2, 0.4 }, { 0.3, 2.1, -0.5 }, { 0.5, 0.4, 1.9 }, { 0.6, 0.6, 0.4 } };
            const int s = check_insphere( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ], p[ 4 ] );
            ASSERT_NE( s, 0 );
            EXPECT_EQ( check_insphere( p[ 1 ], p[ 0 ], p[ 2 ], p[ 3 ], p[ 4 ] ), -s );
            EXPECT_EQ( check_insphere( p[ 1 ], p[ 2 ], p[ 0 ], p[ 3 ], p[ 4 ] ), s );
        }

        TEST( Predicates, GuaranteedRange )
        {
            EXPECT_TRUE( in_guaranteed_range( 0.0 ) );
            EXPECT_TRUE( in_guaranteed_range( -1.0 ) );
            EXPECT_TRUE( in_guaranteed_range( max_abs_coordinate ) );
            EXPECT_TRUE( in_guaranteed_range( -min_abs_nonzero_coordinate ) );
            EXPECT_FALSE( in_guaranteed_range( max_abs_coordinate * 2.0 ) );
            EXPECT_FALSE( in_guaranteed_range( min_abs_nonzero_coordinate * 0.5 ) );
        }
    } // namespace
} // namespace tetramesh::geometry
