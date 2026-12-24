#include "tetramesh/support/equal_run.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::support
{
    namespace
    {
        TEST( EqualRun, EndsWhereTheValueOrItsKeyChanges )
        {
            const std::vector<int> v{ 4, 4, 5, 14, 14, 14 };
            const std::span<const int> all( v );
            EXPECT_EQ( equal_run( all, 0 ).size(), 2u );
            EXPECT_EQ( equal_run( all, 1 ).size(), 1u );
            EXPECT_EQ( equal_run( all, 2 ).size(), 1u );
            EXPECT_EQ( equal_run( all, 3 ).size(), 3u );
            EXPECT_EQ( equal_run( all, 3 ).data(), v.data() + 3 );
            const auto is_even = []( int x )
            {
                return x % 2 == 0;
            };
            EXPECT_EQ( equal_run( all, 0, is_even ).size(), 2u );
            EXPECT_EQ( equal_run( all, 3, is_even ).size(), 3u );
        }
    } // namespace
} // namespace tetramesh::support
