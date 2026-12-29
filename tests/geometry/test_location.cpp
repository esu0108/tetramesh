#include "tetramesh/geometry/location.hpp"

#include <gtest/gtest.h>

namespace tetramesh::geometry
{
    namespace
    {
        TEST( LocateInTriangle, AllFaceTypes2d )
        {
            const point2d a{ 0, 0 }, b{ 4, 0 }, c{ 0, 4 };
            auto loc = locate_in_triangle( point2d{ 1, 1 }, a, b, c );
            EXPECT_TRUE( loc.strictly_inside( 3 ) );

            loc = locate_in_triangle( point2d{ 2, 0 }, a, b, c ); // edge ab
            EXPECT_TRUE( loc.inside );
            EXPECT_EQ( loc.support, 0b011 );

            loc = locate_in_triangle( point2d{ 2, 2 }, a, b, c ); // edge bc
            EXPECT_EQ( loc.support, 0b110 );

            loc = locate_in_triangle( c, a, b, c );
            EXPECT_EQ( loc.support, 0b100 );

            loc = locate_in_triangle( point2d{ 3, 3 }, a, b, c );
            EXPECT_FALSE( loc.inside );

            // Clockwise.
            EXPECT_EQ( locate_in_triangle( point2d{ 2, 0 }, a, c, b ).support, 0b101 );
            EXPECT_TRUE( locate_in_triangle( point2d{ 1, 1 }, a, c, b ).strictly_inside( 3 ) );
        }

        TEST( LocateInTetrahedron, AllFaceTypesAndOrientations )
        {
            const point3d v[ 4 ] = { { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 4 } };
            for ( bool flip : { false, true } )
            {
                const point3d& b = flip ? v[ 2 ] : v[ 1 ];
                const point3d& c = flip ? v[ 1 ] : v[ 2 ];
                // Vertices 1 and 2 are swapped when flipped.
                auto remap = [ flip ]( unsigned m ) -> unsigned
                {
                    if ( !flip ) return m;
                    const unsigned b1 = ( m >> 1 ) & 1u, b2 = ( m >> 2 ) & 1u;
                    return ( m & 0b1001u ) | ( b1 << 2 ) | ( b2 << 1 );
                };
                EXPECT_TRUE( locate_in_tetrahedron( { 1, 1, 1 }, v[ 0 ], b, c, v[ 3 ] ).strictly_inside( 4 ) );
                EXPECT_EQ( locate_in_tetrahedron( { 1, 1, 0 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b0111 ) ); // face z = 0
                EXPECT_EQ( locate_in_tetrahedron( { 2, 0, 0 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b0011 ) ); // edge 0-1
                EXPECT_EQ( locate_in_tetrahedron( { 0, 0, 4 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b1000 ) ); // vertex 3
                EXPECT_EQ( locate_in_tetrahedron( { 1, 1, 2 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b1110 ) ); // x + y + z = 4
                EXPECT_FALSE( locate_in_tetrahedron( { 2, 2, 1 }, v[ 0 ], b, c, v[ 3 ] ).inside );
                EXPECT_FALSE( locate_in_tetrahedron( { -0x1p-60, 1, 1 }, v[ 0 ], b, c, v[ 3 ] ).inside );
            }
        }
    } // namespace
} // namespace tetramesh::geometry
