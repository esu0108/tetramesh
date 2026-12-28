#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/rounds/work_shares.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <random>
#include <vector>

namespace tetramesh::rounds
{
    namespace
    {
        TEST( RegionOptions, NumberOfRegions )
        {
            region_options automatic{ .min_work = 100, .min_vertices = 1000 };
            EXPECT_EQ( automatic.count( 199, 1000000 ), 1u );
            EXPECT_EQ( automatic.count( 500, 1000000 ), 5u );
            EXPECT_EQ( automatic.count( 500, 3000 ), 3u );
            EXPECT_EQ( automatic.count( 1000000, 100000000 ), 32u );
            automatic.number = 1;
            EXPECT_EQ( automatic.count( 1000000, 1000000 ), 1u );
            automatic.number = 7;
            EXPECT_EQ( automatic.count( 16 * 7 - 1, 10 ), 1u );
            EXPECT_EQ( automatic.count( 16 * 7, 10 ), 7u );
        }

        TEST( RegionOptions, AutomaticRegionsBecomeFewer )
        {
            region_options options{ .min_work = 100, .min_vertices = 1 };
            const std::size_t plenty = 1000000;
            EXPECT_EQ( options.count( plenty, plenty, 32 ), 16u );
            EXPECT_EQ( options.count( plenty, plenty, 7 ), 4u );
            EXPECT_EQ( options.count( plenty, plenty, 4 ), 4u );
            EXPECT_EQ( options.count( plenty, plenty, 3 ), 3u );
            EXPECT_EQ( options.count( 500, plenty, 32 ), 5u );
            options.number = 12;
            EXPECT_EQ( options.count( plenty, plenty, 12 ), 12u );
        }

        TEST( WorkShares, EveryItemIsWorkedOnOrLeft )
        {
            std::mt19937_64 rng( 3 );
            const auto random = [ & ]
            {
                return static_cast<double>( rng() >> 11 ) * 0x1p-53;
            };
            std::vector<geometry::point3d> points( 2000 );
            for ( auto& p : points )
                for ( double& x : p ) x = random();
            auto built = delaunay::triangulation::build( points );
            ASSERT_TRUE( built );
            const auto tets = built->finite_tetrahedra();
            std::vector<std::size_t> items( tets.size() );
            std::iota( items.begin(), items.end(), std::size_t{ 0 } );
            std::vector<geometry::point3d> places;
            for ( const auto& t : tets ) places.push_back( points[ t[ 0 ] ] );

            editing::constrained_mesh mesh( std::move( *built ), {}, {}, {} );
            region_round round( mesh, places, 4, 0, 2 );
            std::vector<work_share> shares = share_work( round, items, places,
                                                         [ & ]( const round_region& region, std::size_t j )
                                                         {
                                                             return region.owns( tets[ j ] );
                                                         } );
            ASSERT_EQ( shares.size(), 4u );
            std::vector<std::vector<std::size_t>> done( 4 );
            std::vector<std::size_t> seen;
            round.for_each_region(
                [ & ]( std::size_t k )
                {
                    shares[ k ].run(
                        [ & ]( std::size_t j )
                        {
                            if ( j % 10 == 0 ) return false;
                            done[ k ].push_back( j );
                            return true;
                        } );
                } );
            for ( std::size_t k = 0; k < 4; ++k )
            {
                EXPECT_GT( shares[ k ].owned(), shares[ k ].size() / 3 );
                EXPECT_LT( shares[ k ].owned(), shares[ k ].size() );
                EXPECT_TRUE( std::is_sorted( done[ k ].begin(), done[ k ].end() ) );
                for ( const std::size_t j : done[ k ] ) EXPECT_TRUE( round.region( k ).owns( tets[ j ] ) );
                seen.insert( seen.end(), done[ k ].begin(), done[ k ].end() );
            }
            const std::vector<std::size_t> left = left_items( shares );
            EXPECT_TRUE( std::is_sorted( left.begin(), left.end() ) );
            seen.insert( seen.end(), left.begin(), left.end() );
            std::sort( seen.begin(), seen.end() );
            EXPECT_EQ( seen, items );
        }
    } // namespace
} // namespace tetramesh::rounds
