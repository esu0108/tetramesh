#include "tetramesh/rounds/spatial_regions.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <random>
#include <set>
#include <vector>

namespace tetramesh::rounds
{
    namespace
    {
        // x is the longest extent, then y.
        std::vector<geometry::point3d> random_points( std::size_t n )
        {
            std::mt19937 random( 1 );
            const auto up_to = [ & ]( double high )
            {
                return high * static_cast<double>( random() ) / 4294967296.0;
            };
            std::vector<geometry::point3d> points;
            for ( std::size_t i = 0; i < n; ++i ) points.push_back( { up_to( 4 ), up_to( 2 ), up_to( 1 ) } );
            return points;
        }

        std::vector<region_id> regions_of( const std::vector<geometry::point3d>& points, const spatial_regions& s )
        {
            std::vector<region_id> regions;
            for ( const auto& p : points ) regions.push_back( s.region_of( p ) );
            return regions;
        }

        TEST( SpatialRegions, HaveEqualSharesOfThePoints )
        {
            const auto points = random_points( 1000 );
            for ( const std::size_t count : { 1u, 2u, 5u, 8u, 32u } )
            {
                std::vector<std::size_t> share( count, 0 );
                for ( const region_id r : regions_of( points, spatial_regions( points, count, 0, 1 ) ) )
                {
                    ASSERT_LT( r, count );
                    ++share[ r ];
                }
                const auto [ low, high ] = std::minmax_element( share.begin(), share.end() );
                EXPECT_LE( *high - *low, 5u ) << count;
            }
        }

        TEST( SpatialRegions, SplitTheChosenAxisFirst )
        {
            const auto points = random_points( 1000 );
            for ( const std::size_t rank : { 0u, 1u, 2u } )
            {
                const spatial_regions s( points, 2, rank, 1 );
                std::vector<double> first, second; // along the axis
                for ( const auto& p : points ) ( s.region_of( p ) == 0 ? first : second ).push_back( p[ rank ] );
                EXPECT_LT( *std::max_element( first.begin(), first.end() ),
                           *std::min_element( second.begin(), second.end() ) );
            }
        }

        TEST( SpatialRegions, DoNotDependOnTheThreadCount )
        {
            const auto points = random_points( 5000 );
            EXPECT_EQ( regions_of( points, spatial_regions( points, 32, 1, 1 ) ),
                       regions_of( points, spatial_regions( points, 32, 1, 4 ) ) );
        }

        TEST( SpatialRegions, FewPoints )
        {
            const auto points = random_points( 3 );
            const auto regions = regions_of( points, spatial_regions( points, 8, 0, 1 ) );
            EXPECT_EQ( std::set<region_id>( regions.begin(), regions.end() ).size(), 3u );
            EXPECT_EQ( spatial_regions( {}, 4, 0, 1 ).region_of( { 0, 0, 0 } ), 0u );
        }

        TEST( SpatialRegions, BoundsContainTheRegionOnly )
        {
            const auto points = random_points( 2000 );
            for ( const std::size_t count : { 1u, 2u, 5u, 32u } )
            {
                const spatial_regions s( points, count, 1, 1 );
                for ( region_id r = 0; r < count; ++r )
                {
                    const geometry::bounding_box box = s.bounds( r );
                    for ( const auto& p : points )
                    {
                        // Those on an upper border belong to the next region.
                        const bool below = p[ 0 ] < box.hi[ 0 ] && p[ 1 ] < box.hi[ 1 ] && p[ 2 ] < box.hi[ 2 ];
                        EXPECT_EQ( s.region_of( p ) == r, box.contains( p ) && below );
                    }
                }
            }
        }
    } // namespace
} // namespace tetramesh::rounds
