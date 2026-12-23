// Failed allocations are results; exceptions of the user's functions reach the caller.

#include "meshes.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>

#include <gtest/gtest.h>

#include <array>
#include <atomic>
#include <new>
#include <stdexcept>

namespace tetramesh
{
    namespace
    {
        struct user_error : std::runtime_error
        {
            user_error() : std::runtime_error( "from the size function" ) {}
        };

        // Throws on its n-th call.
        template <class E>
        size_field throwing_size( std::atomic<int>& calls, int n )
        {
            size_field f;
            f.function = [ &calls, n ]( const std::array<double, 3>&, std::int32_t ) -> double
            {
                if ( ++calls == n ) throw E();
                return 0.3;
            };
            return f;
        }
    } // namespace

    TEST( Api, FailedAllocationIsOutOfMemory )
    {
        const test::mesh box = test::box_mesh();
        std::atomic<int> calls{ 0 };
        generate_options o;
        o.refinement.enabled = true;
        o.refinement.size = throwing_size<std::bad_alloc>( calls, 50 );
        o.threads = 2;
        const auto r = generate( box.view(), o );
        ASSERT_FALSE( r );
        EXPECT_EQ( r.error().code, error_code::out_of_memory );
        EXPECT_GE( calls.load(), 50 );
    }

    TEST( Api, ExceptionsOfUserFunctionsReachTheCaller )
    {
        const test::mesh box = test::box_mesh();
        std::atomic<int> calls{ 0 };
        generate_options o;
        o.refinement.enabled = true;
        o.refinement.size = throwing_size<user_error>( calls, 50 );
        o.threads = 2;
        EXPECT_THROW( ( void )generate( box.view(), o ), user_error );

        generate_options g;
        g.refinement.enabled = true;
        g.refinement.size.global_size = 0.5;
        const auto mesh = generate( box.view(), g );
        ASSERT_TRUE( mesh );
        calls = 0;
        adapt_options a;
        a.refinement.size = throwing_size<user_error>( calls, 5 );
        EXPECT_THROW( ( void )refine_mesh( mesh->mesh, box.view(), a ), user_error );
        calls = 0;
        a.refinement.size = throwing_size<std::bad_alloc>( calls, 5 );
        const auto r = refine_mesh( mesh->mesh, box.view(), a );
        ASSERT_FALSE( r );
        EXPECT_EQ( r.error().code, error_code::out_of_memory );
    }
} // namespace tetramesh
