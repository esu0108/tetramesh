#include <tetramesh/error.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/version.hpp>

#include <gtest/gtest.h>

#include <cstdint>
#include <string>

namespace tetramesh
{
    TEST( Version, MatchesProject )
    {
        const version_info v = version();
        EXPECT_EQ( v.major, TETRAMESH_VERSION_MAJOR );
        EXPECT_EQ( v.minor, TETRAMESH_VERSION_MINOR );
        EXPECT_EQ( v.patch, TETRAMESH_VERSION_PATCH );
        EXPECT_EQ( version_string(), TETRAMESH_VERSION_STRING );
        EXPECT_EQ( version_string(),
                   std::to_string( v.major ) + "." + std::to_string( v.minor ) + "." + std::to_string( v.patch ) );
    }

    TEST( Index, InvalidIsDistinctFromEveryValidIndex )
    {
        EXPECT_EQ( invalid_index, 0xFFFFFFFFu );
        EXPECT_EQ( checked_index( 0 ), index_t{ 0 } );
        EXPECT_EQ( checked_index( std::uint64_t{ 0xFFFFFFFEu } ), index_t{ 0xFFFFFFFEu } );
        EXPECT_FALSE( checked_index( std::uint64_t{ 0xFFFFFFFFu } ).has_value() );
        EXPECT_FALSE( checked_index( std::uint64_t{ 1 } << 32 ).has_value() );
        EXPECT_FALSE( checked_index( -1 ).has_value() );
        EXPECT_FALSE( checked_index( std::int64_t{ -5 } ).has_value() );
    }

    TEST( ErrorCode, ToString )
    {
        EXPECT_EQ( to_string( error_code::boundary_recovery_failure ), "boundary_recovery_failure" );
        EXPECT_EQ( to_string( error_code::internal_error ), "internal_error" );
    }
} // namespace tetramesh
