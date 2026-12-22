#pragma once

#include "reference_predicates.hpp"
#include "tetramesh/geometry/predicates.hpp"

#include <gtest/gtest.h>

namespace tetramesh::geometry::testutil
{
    // Each helper compares the predicate, its exact part and its filter with the
    // reference, and returns the sign.

    inline int check_orient2d( const point2d& a, const point2d& b, const point2d& c )
    {
        const int ref = test::ref_orient2d( a, b, c );
        EXPECT_EQ( to_int( orient2d( a, b, c ) ), ref );
        EXPECT_EQ( to_int( orient2d_exact( a, b, c ) ), ref );
        if ( const auto f = orient2d_filter( a, b, c ) )
        {
            EXPECT_EQ( to_int( *f ), ref );
        }
        return ref;
    }

    inline int check_orient3d( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        const int ref = test::ref_orient3d( a, b, c, d );
        EXPECT_EQ( to_int( orient3d( a, b, c, d ) ), ref );
        EXPECT_EQ( to_int( orient3d_exact( a, b, c, d ) ), ref );
        if ( const auto f = orient3d_filter( a, b, c, d ) )
        {
            EXPECT_EQ( to_int( *f ), ref );
        }
        return ref;
    }

    inline int check_incircle( const point2d& a, const point2d& b, const point2d& c, const point2d& d )
    {
        const int ref = test::ref_incircle( a, b, c, d );
        EXPECT_EQ( to_int( incircle( a, b, c, d ) ), ref );
        EXPECT_EQ( to_int( incircle_exact( a, b, c, d ) ), ref );
        if ( const auto f = incircle_filter( a, b, c, d ) )
        {
            EXPECT_EQ( to_int( *f ), ref );
        }
        return ref;
    }

    inline int check_insphere( const point3d& a, const point3d& b, const point3d& c, const point3d& d,
                               const point3d& e )
    {
        const int ref = test::ref_insphere( a, b, c, d, e );
        EXPECT_EQ( to_int( insphere( a, b, c, d, e ) ), ref );
        EXPECT_EQ( to_int( insphere_exact( a, b, c, d, e ) ), ref );
        if ( const auto f = insphere_filter( a, b, c, d, e ) )
        {
            EXPECT_EQ( to_int( *f ), ref );
        }
        return ref;
    }
} // namespace tetramesh::geometry::testutil
