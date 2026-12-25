#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/spatial/overlapping_pairs.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh::spatial
{
    namespace
    {
        using geometry::point3d;

        struct segments
        {
            std::vector<std::array<point3d, 2>> ends;
            box_tree tree;

            explicit segments( std::vector<std::array<point3d, 2>> all ) : ends( std::move( all ) )
            {
                std::vector<geometry::bounding_box> boxes( ends.size() );
                for ( std::size_t i = 0; i < ends.size(); ++i )
                    for ( const point3d& p : ends[ i ] ) boxes[ i ].include( p );
                std::vector<index_t> items( ends.size() );
                std::iota( items.begin(), items.end(), index_t{ 0 } );
                tree = box_tree( std::move( items ), boxes );
            }
            [[nodiscard]] double distance2( const point3d& p, index_t i ) const
            {
                return geometry::segment_distance2( p, ends[ i ][ 0 ], ends[ i ][ 1 ] );
            }
            [[nodiscard]] box_tree::nearest_item nearest( const point3d& p, double limit2 ) const
            {
                return tree.nearest( p, limit2,
                                     [ & ]( index_t i )
                                     {
                                         return distance2( p, i );
                                     } );
            }
            [[nodiscard]] box_tree::nearest_item nearest_of_all( const point3d& p, double limit2 ) const
            {
                box_tree::nearest_item best{ limit2, invalid_index };
                for ( index_t i = 0; i < ends.size(); ++i )
                    if ( distance2( p, i ) < best.distance2 ) best = { distance2( p, i ), i };
                return best;
            }
        };

        TEST( BoxTree, NearestIsThatOfAllItems )
        {
            std::mt19937 rng( 5 );
            // Few different coordinates: many items at the same distance.
            std::uniform_int_distribution<int> coordinate( 0, 6 );
            const auto point = [ & ]
            {
                return point3d{ 1.0 * coordinate( rng ), 1.0 * coordinate( rng ), 1.0 * coordinate( rng ) };
            };
            std::vector<std::array<point3d, 2>> ends( 500 );
            for ( auto& e : ends )
            {
                e[ 0 ] = point();
                e[ 1 ] = { e[ 0 ][ 0 ] + 1, e[ 0 ][ 1 ], e[ 0 ][ 2 ] };
            }
            const segments s( ends );
            std::size_t none = 0;
            for ( int k = 0; k < 2000; ++k )
            {
                const point3d p = geometry::scale( point(), 1.3 );
                for ( const double limit2 : { std::numeric_limits<double>::infinity(), 1.0, 0.1 } )
                {
                    const auto a = s.nearest( p, limit2 ), b = s.nearest_of_all( p, limit2 );
                    EXPECT_EQ( a.item, b.item );
                    EXPECT_EQ( a.distance2, b.distance2 );
                    none += a.item == invalid_index ? 1 : 0;
                }
            }
            EXPECT_GT( none, 0u );
        }

        TEST( BoxTree, NearestOfTheAcceptedItems )
        {
            std::vector<std::array<point3d, 2>> ends;
            for ( int i = 0; i < 200; ++i ) ends.push_back( { point3d{ 1.0 * i, 0, 0 }, point3d{ 1.0 * i, 1, 0 } } );
            const segments s( ends );
            for ( int k = 0; k < 200; ++k )
            {
                const point3d p{ 1.0 * k, 0.5, 0.25 };
                double nearest = std::numeric_limits<double>::infinity();
                std::size_t asked = 0;
                const auto found = s.tree.nearest(
                    p, nearest,
                    [ & ]( index_t i )
                    {
                        return s.distance2( p, i );
                    },
                    [ & ]( index_t i )
                    {
                        ++asked;
                        EXPECT_LE( s.distance2( p, i ), nearest );
                        if ( i % 10 != 3 ) return false;
                        nearest = s.distance2( p, i );
                        return true;
                    } );
                // The smaller one of two at the same distance.
                const int expected = std::clamp( ( k + 1 ) / 10 * 10 + 3, 3, 193 );
                EXPECT_EQ( found.item, static_cast<index_t>( expected ) ) << k;
                EXPECT_LT( asked, 100u );
            }
        }

        // Of every size, so that all shapes of the tree occur.
        TEST( BoxTree, OverlappingPairsAreThoseOfAllBoxes )
        {
            std::mt19937 rng( 9 );
            std::uniform_real_distribution<double> coordinate( 0, 10 );
            std::vector<geometry::bounding_box> boxes;
            for ( std::size_t n = 0; n < 1200; n += n < 40 ? 1 : 387 )
            {
                while ( boxes.size() < n )
                {
                    const point3d p{ coordinate( rng ), coordinate( rng ), coordinate( rng ) };
                    geometry::bounding_box box;
                    box.include( p );
                    box.include( point3d{ p[ 0 ] + 1, p[ 1 ] + 1, p[ 2 ] + 1 } );
                    boxes.push_back( box );
                }
                const auto accept = []( index_t i, index_t j )
                {
                    return ( i + j ) % 3 != 0;
                };
                std::vector<index_pair> expected;
                for ( index_t i = 0; i < n; ++i )
                    for ( index_t j = i + 1; j < n; ++j )
                        if ( accept( i, j ) && boxes[ i ].overlaps( boxes[ j ] ) ) expected.push_back( { i, j } );
                auto pairs = overlapping_pairs( boxes, 1, accept );
                EXPECT_EQ( pairs, overlapping_pairs( boxes, 4, accept ) );
                EXPECT_TRUE( std::ranges::is_sorted( pairs, {},
                                                     []( const index_pair& p )
                                                     {
                                                         return p[ 0 ];
                                                     } ) );
                std::ranges::sort( pairs );
                EXPECT_EQ( pairs, expected ) << n;
            }
        }

        TEST( BoxTree, AnEmptyTreeHasNoNearestItem )
        {
            const auto found = segments( {} ).nearest( { 0, 0, 0 }, 4.0 );
            EXPECT_EQ( found.item, invalid_index );
            EXPECT_EQ( found.distance2, 4.0 );
        }

        TEST( BoxTree, ExtendedBoxesAreFound )
        {
            std::vector<std::array<point3d, 2>> ends( 100 );
            for ( std::size_t i = 0; i < ends.size(); ++i )
            {
                const double x = static_cast<double>( i );
                ends[ i ] = { point3d{ x, 0, 0 }, point3d{ x, 1, 0 } };
            }
            segments s( ends );
            const point3d far_away{ 50, 40, 30 };
            for ( const index_t i : { 0u, 37u, 99u } )
            {
                geometry::bounding_box box;
                box.include( far_away );
                s.tree.extend( i, box );
            }
            std::vector<index_t> found;
            s.tree.traverse(
                [ & ]( const geometry::bounding_box& b )
                {
                    return b.contains( far_away );
                },
                [ & ]( index_t i )
                {
                    found.push_back( i );
                    return true;
                } );
            for ( const index_t i : { 0u, 37u, 99u } ) EXPECT_EQ( std::ranges::count( found, i ), 1 );
            EXPECT_LT( found.size(), 20u );
        }
    } // namespace
} // namespace tetramesh::spatial
