#include "tetramesh/support/small_sort.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstdint>

namespace tetramesh::support
{
    namespace
    {
        TEST( SmallSort, MatchesStdSortForAllSmallInputs )
        {
            for ( int code = 0; code < 4 * 4 * 4 * 4; ++code )
            {
                std::array<std::uint32_t, 4> v4{};
                int x = code;
                for ( auto& e : v4 )
                {
                    e = static_cast<std::uint32_t>( x % 4 );
                    x /= 4;
                }
                auto expected4 = v4;
                std::sort( expected4.begin(), expected4.end() );
                EXPECT_EQ( sorted( v4 ), expected4 ) << code;
                const std::array<std::uint32_t, 3> v3{ v4[ 0 ], v4[ 1 ], v4[ 2 ] };
                auto expected3 = v3;
                std::sort( expected3.begin(), expected3.end() );
                EXPECT_EQ( sorted( v3 ), expected3 ) << code;
            }
        }
    } // namespace
} // namespace tetramesh::support
