#include "tetramesh/optimize/attempt_memory.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstdint>
#include <vector>

namespace tetramesh::optimize
{
    namespace
    {
        TEST( AttemptMemory, AnEdgeIsTriedAgainOnceAnEndWasTouched )
        {
            attempt_memory memory;
            const std::uint64_t edge = support::directed_edge_key( 3, 7 );
            EXPECT_FALSE( memory.edge_would_fail( edge ) );
            memory.touch( 3 );
            memory.edge_failed( edge );
            EXPECT_TRUE( memory.edge_would_fail( edge ) );
            EXPECT_FALSE( memory.edge_would_fail( support::directed_edge_key( 7, 3 ) ) );
            memory.touch( 5 );
            EXPECT_TRUE( memory.edge_would_fail( edge ) );
            memory.touch( 7 );
            EXPECT_FALSE( memory.edge_would_fail( edge ) );
        }

        TEST( AttemptMemory, AVertexIsTriedAgainOnceItWasTouched )
        {
            attempt_memory memory;
            EXPECT_FALSE( memory.vertex_would_fail( 4 ) );
            memory.vertex_failed( 4 ); // before any change
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
            memory.touch( 2 );
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
            memory.touch( 4 );
            EXPECT_FALSE( memory.vertex_would_fail( 4 ) );
            memory.vertex_failed( 4 );
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
        }

        TEST( AttemptMemory, ARegionSeesTheSharedRecordsAndMergesItsOwn )
        {
            attempt_memory memory;
            memory.reserve( 10 );
            const std::uint64_t before = support::directed_edge_key( 1, 2 ),
                                inside = support::directed_edge_key( 3, 4 );
            memory.edge_failed( before );
            attempt_memory region( memory );
            EXPECT_TRUE( region.edge_would_fail( before ) );
            region.touch( 3 );
            region.edge_failed( inside );
            EXPECT_TRUE( region.edge_would_fail( inside ) );
            EXPECT_FALSE( memory.edge_would_fail( inside ) );
            const std::array<const attempt_memory*, 1> regions{ &region };
            memory.merge( regions, 1 );
            EXPECT_TRUE( memory.edge_would_fail( inside ) );
            memory.touch( 4 );
            EXPECT_FALSE( memory.edge_would_fail( inside ) );
        }

        TEST( AttemptMemory, ForgettingStaleRecordsChangesNoAnswer )
        {
            constexpr index_t n = 6000;
            attempt_memory memory;
            for ( index_t v = 0; v < n; ++v ) memory.edge_failed( support::directed_edge_key( v, v + 1 ) );
            for ( index_t v = 0; v < n; v += 3 ) memory.touch( v );
            std::vector<bool> expected;
            for ( index_t v = 0; v < n; ++v )
                expected.push_back( memory.edge_would_fail( support::directed_edge_key( v, v + 1 ) ) );
            memory.forget_stale( 2 );
            for ( index_t v = 0; v < n; ++v )
                ASSERT_EQ( memory.edge_would_fail( support::directed_edge_key( v, v + 1 ) ), expected[ v ] ) << v;
        }
    } // namespace
} // namespace tetramesh::optimize
