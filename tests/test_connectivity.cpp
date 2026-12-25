#include "tetramesh/surface/connectivity.hpp"

#include <tetramesh/index.hpp>

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using surface::connectivity;
        using triangles = std::vector<std::array<index_t, 3>>;

        TEST( Connectivity, ByAnEdge )
        {
            const connectivity c = surface::connectivity_of( triangles{ { 0, 1, 2 }, { 2, 1, 3 } } );
            EXPECT_EQ( c.pieces, 1u );
            EXPECT_EQ( c.separate_pieces, 1u );
            for ( index_t v = 0; v < 4; ++v ) EXPECT_EQ( c.fans.at( v ), 1u ) << v;
        }

        TEST( Connectivity, ByAVertexOnly )
        {
            const connectivity c = surface::connectivity_of( triangles{ { 0, 1, 2 }, { 0, 3, 4 } } );
            EXPECT_EQ( c.pieces, 2u );
            EXPECT_EQ( c.separate_pieces, 1u );
            EXPECT_EQ( c.fans.at( 0 ), 2u );
            EXPECT_EQ( c.fans.at( 1 ), 1u );
        }

        TEST( Connectivity, NotAtAll )
        {
            const connectivity c = surface::connectivity_of( triangles{ { 0, 1, 2 }, { 3, 4, 5 } } );
            EXPECT_EQ( c.pieces, 2u );
            EXPECT_EQ( c.separate_pieces, 2u );
        }

        TEST( Connectivity, AllAroundAVertex )
        {
            const connectivity c =
                surface::connectivity_of( triangles{ { 0, 1, 2 }, { 0, 2, 3 }, { 0, 3, 4 }, { 0, 4, 1 } } );
            EXPECT_EQ( c.pieces, 1u );
            EXPECT_EQ( c.fans.at( 0 ), 1u );
        }

        TEST( Connectivity, OfNothing )
        {
            const connectivity c = surface::connectivity_of( {} );
            EXPECT_EQ( c.pieces, 0u );
            EXPECT_TRUE( c.fans.empty() );
        }
    } // namespace
} // namespace tetramesh
