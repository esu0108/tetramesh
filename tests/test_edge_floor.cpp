#include "tetramesh/refine/edge_floor.hpp"

#include <gtest/gtest.h>

#include <limits>

namespace tetramesh::refine
{
    TEST( EdgeFloor, LargerOfTheGlobalAndTheLocalBound )
    {
        constexpr double inf = std::numeric_limits<double>::infinity();
        EXPECT_EQ( edge_floor().at( 1 ), 0 );
        // Without a size.
        const edge_floor plain( 0.25, 0.5, inf );
        EXPECT_EQ( plain.at( 4 ), 2 );
        EXPECT_EQ( plain.at( 0.1 ), 0.25 );
        EXPECT_EQ( plain.at( inf ), 0.25 ); // nothing local to respect
        EXPECT_EQ( edge_floor( 0.25, 0, inf ).at( inf ), 0.25 );
        EXPECT_EQ( edge_floor( 0.25, 0, 1 ).at( 4 ), 1.0 / 32 );
        // The size limits both.
        const edge_floor sized( 0.25, 0.5, 1 );
        EXPECT_EQ( sized.at( 4 ), 0.25 );
        EXPECT_EQ( sized.at( 0.25 ), 0.125 );
        EXPECT_EQ( sized.at( 0 ), 1.0 / 32 );
        EXPECT_EQ( sized.with_local_scaled( 0.5 ).at( 4 ), 0.125 );
        EXPECT_EQ( sized.with_local_scaled( 0.5 ).at( 0.25 ), 0.0625 );
    }
} // namespace tetramesh::refine
