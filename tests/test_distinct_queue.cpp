#include "tetramesh/refine/distinct_queue.hpp"
#include "tetramesh/support/flat_hash_map.hpp"

#include <gtest/gtest.h>

#include <cstdint>
#include <deque>

namespace tetramesh::refine
{
    namespace
    {
        using edge_queue = distinct_queue<std::uint64_t, support::mix_hash>;

        TEST( DistinctQueue, NothingWaitsTwice )
        {
            edge_queue q;
            q.push( 7 );
            q.push( 3, 10 );
            q.push( 7, 11 ); // keeps its place
            q.push( 3, 12 );
            q.push( 3 ); // tells nothing about the tetrahedron
            ASSERT_EQ( q.size(), 2u );
            const auto first = q.pop(), second = q.pop();
            ASSERT_TRUE( first && second );
            EXPECT_EQ( first->key, 7u );
            EXPECT_EQ( first->tetrahedron, 11u );
            EXPECT_EQ( second->key, 3u );
            EXPECT_EQ( second->tetrahedron, 12u );
            EXPECT_FALSE( q.pop() );
        }

        TEST( DistinctQueue, WhatWasTakenOutCanWaitAgain )
        {
            edge_queue q;
            q.push( 7, 10 );
            ASSERT_TRUE( q.pop() );
            q.push( 7 );
            q.push( 3, 11 );
            EXPECT_EQ( q.take(), ( std::deque<std::uint64_t>{ 7, 3 } ) );
            q.push( 3 );
            const auto e = q.pop();
            ASSERT_TRUE( e );
            EXPECT_EQ( e->tetrahedron, invalid_index );
            q.push( 7, 12 );
            q.clear();
            EXPECT_EQ( q.size(), 0u );
            q.push( 7 );
            EXPECT_EQ( q.size(), 1u );
        }
    } // namespace
} // namespace tetramesh::refine
