#include <tetramesh/error.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/version.hpp>

#include <gtest/gtest.h>

#include <cstdint>
#include <expected>
#include <string>
#include <utility>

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

    TEST( Result, ValueAndError )
    {
        result<int> ok = 42;
        ASSERT_TRUE( ok );
        EXPECT_EQ( ok.value(), 42 );

        result<int> bad = std::unexpected( error{ error_code::invalid_input, "bad" } );
        ASSERT_FALSE( bad );
        EXPECT_EQ( bad.error().code, error_code::invalid_input );
        EXPECT_EQ( bad.error().message, "bad" );

        result<void> v;
        EXPECT_TRUE( v );
        result<void> verr = std::unexpected( error{ error_code::cancelled, "" } );
        EXPECT_FALSE( verr );
        EXPECT_EQ( verr.error().code, error_code::cancelled );
    }

    TEST( Result, AccessLikeExpected )
    {
        struct pair
        {
            int a;
            int b;
        };
        result<pair> ok = pair{ 1, 2 };
        EXPECT_EQ( ok->b, 2 );
        EXPECT_EQ( ( *ok ).a, 1 );
        const pair moved = *std::move( ok );
        EXPECT_EQ( moved.a, 1 );

        result<int> bad = std::unexpected( error{ error_code::invalid_input, "bad", failure_stage::delaunay } );
        try
        {
            ( void )bad.value();
            FAIL() << "value() did not throw";
        }
        catch ( const std::bad_expected_access<error>& e )
        {
            EXPECT_EQ( e.error().code, error_code::invalid_input );
            EXPECT_EQ( e.error().stage, failure_stage::delaunay );
            EXPECT_EQ( e.error().message, "bad" );
        }
    }

    TEST( ErrorCode, ToString )
    {
        EXPECT_EQ( to_string( error_code::boundary_recovery_failure ), "boundary_recovery_failure" );
        EXPECT_EQ( to_string( error_code::internal_error ), "internal_error" );
    }
} // namespace tetramesh
