#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <gtest/gtest.h>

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

        TEST( BoxTree, AnEmptyTreeHasNoNearestItem )
        {
            const auto found = segments( {} ).nearest( { 0, 0, 0 }, 4.0 );
            EXPECT_EQ( found.item, invalid_index );
            EXPECT_EQ( found.distance2, 4.0 );
        }
    } // namespace
} // namespace tetramesh::spatial
