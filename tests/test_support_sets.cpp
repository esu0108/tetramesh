#include "tetramesh/support/quad_set.hpp"
#include "tetramesh/support/union_find.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <random>
#include <set>
#include <vector>

namespace tetramesh::support
{
    namespace
    {
        // Labels rewritten at every union.
        TEST( UnionFind, MatchesLabels )
        {
            constexpr std::size_t n = 60;
            std::mt19937 random( 1 );
            union_find sets( n );
            std::vector<std::size_t> label( n );
            for ( std::size_t i = 0; i < n; ++i ) label[ i ] = i;
            for ( int step = 0; step < 50; ++step )
            {
                const std::size_t a = random() % n, b = random() % n;
                sets.unite( a, b );
                const std::size_t low = std::min( label[ a ], label[ b ] ), high = std::max( label[ a ], label[ b ] );
                for ( std::size_t& x : label )
                    if ( x == high ) x = low;
                for ( std::size_t i = 0; i < n; ++i ) ASSERT_EQ( sets.find( i ), label[ i ] ) << step;
            }
        }

        TEST( UnionFind, AddsElementsInSetsOfTheirOwn )
        {
            union_find sets;
            EXPECT_EQ( sets.size(), 0u );
            for ( int i = 0; i < 3; ++i ) sets.add();
            sets.unite( 2, 1 );
            sets.add();
            EXPECT_EQ( sets.size(), 4u );
            EXPECT_EQ( sets.find( 2 ), 1u );
            EXPECT_EQ( sets.find( 3 ), 3u );
            sets.clear();
            EXPECT_EQ( sets.size(), 0u );
        }

        TEST( QuadSet, MatchesStdSet )
        {
            std::mt19937 random( 2 );
            const auto key = [ & ]
            {
                std::array<index_t, 4> k{};
                for ( index_t& x : k ) x = static_cast<index_t>( random() % 8 );
                return k;
            };
            quad_set a, b;
            std::set<std::array<index_t, 4>> expected;
            EXPECT_FALSE( a.contains( { 0, 1, 2, 3 } ) );
            for ( int i = 0; i < 1000; ++i )
            {
                const auto k = key();
                ( i % 3 == 0 ? b : a ).insert( k );
                expected.insert( k );
            }
            a.insert( b );
            for ( index_t code = 0; code < 8 * 8 * 8 * 8; ++code )
            {
                const std::array<index_t, 4> k{ code % 8, code / 8 % 8, code / 64 % 8, code / 512 };
                ASSERT_EQ( a.contains( k ), expected.count( k ) == 1 ) << code;
            }
        }
    } // namespace
} // namespace tetramesh::support
