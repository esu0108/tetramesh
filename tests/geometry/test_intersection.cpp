#include "sat_reference.hpp"
#include "tetramesh/geometry/intersection.hpp"

#include <gtest/gtest.h>

#include <array>
#include <random>

namespace tetramesh::geometry
{
    namespace
    {
        TEST( SegmentsIntersect2d, Configurations )
        {
            EXPECT_TRUE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 2, 2 }, point2d{ 0, 2 }, point2d{ 2, 0 } ) ); // cross
            EXPECT_TRUE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 2, 0 }, point2d{ 1, 0 }, point2d{ 1, 5 } ) ); // T
            EXPECT_TRUE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 1, 1 }, point2d{ 1, 1 }, point2d{ 3, 0 } ) ); // endpoint
            EXPECT_TRUE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 2, 2 }, point2d{ 1, 1 }, point2d{ 3, 3 } ) ); // overlap
            EXPECT_TRUE( segments_intersect( point2d{ 0, 0 }, point2d{ 1, 1 }, point2d{ 1, 1 },
                                             point2d{ 3, 3 } ) ); // collinear touch
            EXPECT_FALSE( segments_intersect( point2d{ 0, 0 }, point2d{ 1, 1 }, point2d{ 2, 2 },
                                              point2d{ 3, 3 } ) ); // collinear gap
            EXPECT_FALSE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 2, 0 }, point2d{ 0, 1 }, point2d{ 2, 1 } ) ); // parallel
            EXPECT_FALSE(
                segments_intersect( point2d{ 0, 0 }, point2d{ 2, 0 }, point2d{ 3, 0 }, point2d{ 3, 5 } ) ); // T-miss
            EXPECT_TRUE( segments_intersect( point2d{ 1, 0 }, point2d{ 1, 0 }, point2d{ 0, 0 },
                                             point2d{ 2, 0 } ) ); // point on seg
            EXPECT_FALSE(
                segments_intersect( point2d{ 1, 0x1p-60 }, point2d{ 1, 0x1p-60 }, point2d{ 0, 0 }, point2d{ 2, 0 } ) );
            // Vertical.
            EXPECT_TRUE( segments_intersect( point2d{ 0, 0 }, point2d{ 0, 2 }, point2d{ 0, 1 }, point2d{ 0, 5 } ) );
            EXPECT_FALSE( segments_intersect( point2d{ 0, 0 }, point2d{ 0, 2 }, point2d{ 0, 3 }, point2d{ 0, 5 } ) );
        }

        TEST( SegmentsIntersect3d, Configurations )
        {
            EXPECT_FALSE( segments_intersect( point3d{ 0, 0, 0 }, point3d{ 1, 0, 0 }, point3d{ 0, 1, 1 },
                                              point3d{ 0, -1, 1 } ) ); // skew
            EXPECT_TRUE( segments_intersect( point3d{ 0, 0, 0 }, point3d{ 2, 2, 2 }, point3d{ 0, 2, 2 },
                                             point3d{ 2, 0, 0 } ) ); // cross
            EXPECT_TRUE( segments_intersect( point3d{ 0, 0, 0 }, point3d{ 2, 2, 2 }, point3d{ 1, 1, 1 },
                                             point3d{ 3, 3, 3 } ) ); // collinear overlap
            EXPECT_FALSE(
                segments_intersect( point3d{ 0, 0, 0 }, point3d{ 1, 1, 1 }, point3d{ 2, 2, 2 }, point3d{ 3, 3, 3 } ) );
            EXPECT_TRUE( segments_intersect( point3d{ 0, 0, 5 }, point3d{ 0, 0, 7 }, point3d{ 0, 0, 7 },
                                             point3d{ 0, 0, 9 } ) ); // z-collinear touch
            EXPECT_FALSE( segments_intersect( point3d{ 0, 0, 0 }, point3d{ 2, 2, 2 }, point3d{ 0, 2, 2 + 0x1p-50 },
                                              point3d{ 2, 0, 0 } ) );
        }

        TEST( SegmentIntersectsTriangle, Configurations )
        {
            const point3d a{ 0, 0, 0 }, b{ 4, 0, 0 }, c{ 0, 4, 0 };
            EXPECT_TRUE( segment_intersects_triangle( { 1, 1, -1 }, { 1, 1, 1 }, a, b, c ) );       // through interior
            EXPECT_TRUE( segment_intersects_triangle( { 2, 0, -1 }, { 2, 0, 1 }, a, b, c ) );       // through edge
            EXPECT_TRUE( segment_intersects_triangle( { 0, 0, -1 }, { 0, 0, 1 }, a, b, c ) );       // through vertex
            EXPECT_TRUE( segment_intersects_triangle( { 1, 1, 0 }, { 1, 1, 3 }, a, b, c ) );        // endpoint on face
            EXPECT_FALSE( segment_intersects_triangle( { 1, 1, 0x1p-60 }, { 1, 1, 3 }, a, b, c ) ); // stops short
            EXPECT_FALSE( segment_intersects_triangle( { 3, 3, -1 }, { 3, 3, 1 }, a, b, c ) );      // misses
            EXPECT_TRUE( segment_intersects_triangle( { -1, 1, 0 }, { 5, 1, 0 }, a, b, c ) );       // coplanar crossing
            EXPECT_TRUE( segment_intersects_triangle( { 1, 1, 0 }, { 1, 1, 0 }, a, b, c ) );  // coplanar point inside
            EXPECT_FALSE( segment_intersects_triangle( { 3, 3, 0 }, { 5, 5, 0 }, a, b, c ) ); // coplanar outside
            EXPECT_FALSE( segment_intersects_triangle( { 0, 0, 1 }, { 4, 4, 1 }, a, b, c ) ); // parallel above
        }

        TEST( TrianglesIntersect, Configurations )
        {
            const point3d a{ 0, 0, 0 }, b{ 4, 0, 0 }, c{ 0, 4, 0 };
            EXPECT_TRUE( triangles_intersect( a, b, c, { 1, 1, -1 }, { 1, 1, 1 }, { 5, 5, 1 } ) ); // piercing
            EXPECT_TRUE( triangles_intersect( a, b, c, { 1, 1, 0 }, { 1, 1, 1 }, { 2, 1, 1 } ) );  // vertex on face
            EXPECT_FALSE( triangles_intersect( a, b, c, { 1, 1, 0x1p-60 }, { 1, 1, 1 }, { 2, 1, 1 } ) ); // 2^-60 above
            EXPECT_TRUE( triangles_intersect( a, b, c, { 1, 1, 0 }, { 2, 1, 0 }, { 1, 2, 0 } ) ); // coplanar contained
            EXPECT_TRUE( triangles_intersect( a, b, c, { 3, 3, 0 }, { -1, 1, 0 }, { 3, -1, 0 } ) ); // coplanar overlap
            EXPECT_FALSE( triangles_intersect( a, b, c, { 3, 3, 0 }, { 5, 3, 0 }, { 3, 5, 0 } ) );  // coplanar disjoint
            EXPECT_TRUE(
                triangles_intersect( a, b, c, { 2, 2, 0 }, { 5, 2, 0 }, { 2, 5, 0 } ) ); // coplanar touching at a point
            EXPECT_FALSE( triangles_intersect( a, b, c, { 0, 0, 1 }, { 4, 0, 1 }, { 0, 4, 1 } ) ); // parallel
        }

        TEST( AdjacentTriangles, SharedEdgeAndSharedVertex )
        {
            const point3d u{ 0, 0, 0 }, w{ 1, 0, 0 };
            EXPECT_FALSE( edge_adjacent_triangles_overlap( u, w, { 0, 1, 0 }, { 0, -1, 0 } ) ); // flat, opposite sides
            EXPECT_TRUE( edge_adjacent_triangles_overlap( u, w, { 0, 1, 0 }, { 2, 1, 0 } ) ); // folded onto each other
            EXPECT_FALSE( edge_adjacent_triangles_overlap( u, w, { 0, 1, 0 }, { 0, 1, 0x1p-60 } ) ); // almost folded

            const point3d v{ 0, 0, 0 };
            EXPECT_FALSE(
                vertex_adjacent_triangles_intersect( v, { 1, 0, 0 }, { 1, 1, 0 }, { -1, 0, 0 }, { -1, -1, 0 } ) );
            // An edge of the second from v runs inside the first.
            EXPECT_TRUE(
                vertex_adjacent_triangles_intersect( v, { 2, 0, 0 }, { 0, 2, 0 }, { 1, 1, 0 }, { -1, 1, 0 } ) );
            // The opposite edge pierces the other triangle.
            EXPECT_TRUE(
                vertex_adjacent_triangles_intersect( v, { 4, 0, 0 }, { 0, 4, 0 }, { 1, 1, -1 }, { 1, 1, 1 } ) );
            EXPECT_FALSE(
                vertex_adjacent_triangles_intersect( v, { 4, 0, 0 }, { 0, 4, 0 }, { -1, -1, 1 }, { -1, 0, 1 } ) );
            // In the plane of the other triangle, but outside its wedge.
            EXPECT_FALSE(
                vertex_adjacent_triangles_intersect( v, { 4, 0, 0 }, { 0, 4, 0 }, { -1, -1, 0 }, { 0, 0, 1 } ) );
        }

        // Small integers, so that degenerate cases are frequent.
        TEST( TrianglesIntersect, MatchesSatReferenceOnSmallIntegerGrid )
        {
            std::mt19937_64 rng( 31 );
            std::uniform_int_distribution<int> d( 0, 3 );
            int hits = 0, tested = 0;
            for ( int it = 0; it < 30000; ++it )
            {
                std::array<test::ivec, 6> v;
                for ( auto& p : v ) p = { d( rng ), d( rng ), d( rng ) };
                const auto n1 = test::icross( test::isub( v[ 1 ], v[ 0 ] ), test::isub( v[ 2 ], v[ 0 ] ) );
                const auto n2 = test::icross( test::isub( v[ 4 ], v[ 3 ] ), test::isub( v[ 5 ], v[ 3 ] ) );
                if ( n1 == test::ivec{ 0, 0, 0 } || n2 == test::ivec{ 0, 0, 0 } ) continue; // degenerate triangle
                auto P = [ & ]( int i )
                {
                    const auto& q = v[ static_cast<std::size_t>( i ) ];
                    return point3d{ double( q[ 0 ] ), double( q[ 1 ] ), double( q[ 2 ] ) };
                };
                const bool ref = test::sat_intersect( test::triangle_polytope( v[ 0 ], v[ 1 ], v[ 2 ] ),
                                                      test::triangle_polytope( v[ 3 ], v[ 4 ], v[ 5 ] ) );
                ASSERT_EQ( triangles_intersect( P( 0 ), P( 1 ), P( 2 ), P( 3 ), P( 4 ), P( 5 ) ), ref )
                    << "iteration " << it;
                ASSERT_EQ( triangles_intersect( P( 3 ), P( 5 ), P( 4 ), P( 1 ), P( 0 ), P( 2 ) ), ref )
                    << "symmetry " << it;
                hits += ref;
                ++tested;
            }
            EXPECT_GT( hits, tested / 10 );
            EXPECT_LT( hits, tested * 9 / 10 );
        }

        TEST( TetrahedraIntersect, MatchesSatReferenceOnSmallIntegerGrid )
        {
            std::mt19937_64 rng( 32 );
            std::uniform_int_distribution<int> d( 0, 4 );
            int hits = 0, tested = 0;
            for ( int it = 0; it < 6000; ++it )
            {
                std::array<test::ivec, 4> va, vb;
                for ( auto& p : va ) p = { d( rng ), d( rng ), d( rng ) };
                for ( auto& p : vb ) p = { d( rng ), d( rng ), d( rng ) };
                auto vol = []( const std::array<test::ivec, 4>& t )
                {
                    return test::idot( test::icross( test::isub( t[ 1 ], t[ 0 ] ), test::isub( t[ 2 ], t[ 0 ] ) ),
                                       test::isub( t[ 3 ], t[ 0 ] ) );
                };
                if ( vol( va ) == 0 || vol( vb ) == 0 ) continue;
                point3d a[ 4 ], b[ 4 ];
                for ( int i = 0; i < 4; ++i )
                {
                    const auto& p = va[ static_cast<std::size_t>( i ) ];
                    const auto& q = vb[ static_cast<std::size_t>( i ) ];
                    a[ i ] = { double( p[ 0 ] ), double( p[ 1 ] ), double( p[ 2 ] ) };
                    b[ i ] = { double( q[ 0 ] ), double( q[ 1 ] ), double( q[ 2 ] ) };
                }
                const bool ref = test::sat_intersect( test::tetra_polytope( va ), test::tetra_polytope( vb ) );
                ASSERT_EQ( tetrahedra_intersect( a, b ), ref ) << "iteration " << it;
                hits += ref;
                ++tested;
            }
            EXPECT_GT( hits, tested / 10 );
            EXPECT_LT( hits, tested * 9 / 10 );
        }

        TEST( TetrahedraIntersect, ContainmentAndTouching )
        {
            const point3d big[ 4 ] = { { 0, 0, 0 }, { 8, 0, 0 }, { 0, 8, 0 }, { 0, 0, 8 } };
            const point3d small[ 4 ] = { { 1, 1, 1 }, { 2, 1, 1 }, { 1, 2, 1 }, { 1, 1, 2 } };
            const point3d touching[ 4 ] = {
                { 0, 0, 0 }, { -1, 0, 0 }, { 0, -1, 0 }, { 0, 0, -1 } }; // shares a vertex only
            const point3d apart[ 4 ] = { { 0, 0, -0x1p-40 }, { -1, 0, -1 }, { 0, -1, -1 }, { 1, 1, -1 } };
            EXPECT_TRUE( tetrahedra_intersect( big, small ) );
            EXPECT_TRUE( tetrahedra_intersect( small, big ) );
            EXPECT_TRUE( tetrahedra_intersect( big, touching ) );
            EXPECT_FALSE( tetrahedra_intersect( big, apart ) );
        }
    } // namespace
} // namespace tetramesh::geometry
