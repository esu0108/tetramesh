#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace tetramesh
{
    namespace
    {
        constexpr double inf = std::numeric_limits<double>::infinity();

        TEST( SizeField, EmptyFieldHasNoLimit )
        {
            const size_field f;
            EXPECT_TRUE( check_size_field( f ) );
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), inf );
        }

        TEST( SizeField, SmallestApplicableConstraintWins )
        {
            size_field f;
            f.global_size = 1.0;
            f.balls.push_back( { { 0, 0, 0 }, 1.0, 0.5 } );
            f.boxes.push_back( { { 2, 2, 2 }, { 3, 3, 3 }, 0.25 } );
            f.regions.push_back( { 7, 0.8 } );
            ASSERT_TRUE( check_size_field( f ) );
            EXPECT_EQ( evaluate_size( f, { 5, 5, 5 }, 0 ), 1.0 );     // global only
            EXPECT_EQ( evaluate_size( f, { 0.6, 0.8, 0 }, 0 ), 0.5 ); // on the sphere
            EXPECT_EQ( evaluate_size( f, { 0.6, 0.81, 0 }, 0 ), 1.0 );
            EXPECT_EQ( evaluate_size( f, { 3, 2, 2.5 }, 0 ), 0.25 ); // on the boundary of the box
            EXPECT_EQ( evaluate_size( f, { 5, 5, 5 }, 7 ), 0.8 );    // region
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 7 ), 0.5 );
        }

        TEST( SizeField, FunctionResultIsIgnoredWhenNotPositiveFinite )
        {
            size_field f;
            f.function = []( const std::array<double, 3>& p, std::int32_t )
            {
                return p[ 0 ] > 0 ? 0.1 * p[ 0 ] : -1.0;
            };
            EXPECT_DOUBLE_EQ( evaluate_size( f, { 2, 0, 0 }, 0 ), 0.2 );
            EXPECT_EQ( evaluate_size( f, { -2, 0, 0 }, 0 ), inf );
            f.function = []( const std::array<double, 3>&, std::int32_t )
            {
                return std::nan( "" );
            };
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), inf );
            f.global_size = 3;
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), 3.0 );
        }

        TEST( SizeField, InvalidFieldsAreRejected )
        {
            auto expect_bad = []( const size_field& f )
            {
                const auto r = check_size_field( f );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            };
            size_field a;
            a.global_size = -1;
            expect_bad( a );
            size_field b;
            b.balls.push_back( { { 0, 0, 0 }, -1, 1 } );
            expect_bad( b );
            size_field c;
            c.balls.push_back( { { 0, 0, 0 }, 1, 0 } );
            expect_bad( c );
            size_field d;
            d.boxes.push_back( { { 1, 0, 0 }, { 0, 1, 1 }, 1 } );
            expect_bad( d );
            size_field e;
            e.regions.push_back( { 0, std::nan( "" ) } );
            expect_bad( e );
            size_field g;
            g.global_size = inf;
            expect_bad( g );
        }

        TEST( SizeField, AnalyzeSizeOnAGeneratedMesh )
        {
            auto gen = generate( test::box_mesh().view() ); // unit cube
            ASSERT_TRUE( gen );
            size_field f;
            f.global_size = 2.0;
            auto ok = analyze_size( gen.value().mesh, f );
            EXPECT_EQ( ok.oversized, 0u );
            EXPECT_LE( ok.max_ratio, std::sqrt( 3.0 ) / 2.0 + 1e-15 );
            f.global_size = 0.5;
            auto bad = analyze_size( gen.value().mesh, f );
            EXPECT_EQ( bad.oversized, bad.tetrahedra );
            EXPECT_EQ( bad.violating.size(), bad.tetrahedra );
            EXPECT_GE( bad.max_ratio, 2.0 );
            const size_field none;
            EXPECT_EQ( analyze_size( gen.value().mesh, none ).max_ratio, 0.0 );
        }
    } // namespace
} // namespace tetramesh
