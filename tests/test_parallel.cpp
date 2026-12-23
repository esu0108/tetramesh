#include "tetramesh/support/parallel.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace tetramesh
{
    namespace
    {
        TEST( Parallel, EveryIndexOnceForEveryThreadCount )
        {
            for ( unsigned threads : { 1u, 2u, 3u, 4u, 8u, 0u } )
            {
                for ( std::size_t n : { std::size_t{ 0 }, std::size_t{ 1 }, std::size_t{ 7 }, std::size_t{ 1000 },
                                        std::size_t{ 100003 } } )
                {
                    std::vector<std::atomic<int>> hits( n );
                    support::parallel_for( n, 97, threads,
                                           [ & ]( std::size_t b, std::size_t e )
                                           {
                                               ASSERT_LE( e - b, 97u );
                                               for ( std::size_t i = b; i < e; ++i ) hits[ i ].fetch_add( 1 );
                                           } );
                    for ( std::size_t i = 0; i < n; ++i )
                        ASSERT_EQ( hits[ i ].load(), 1 ) << "threads " << threads << " n " << n << " i " << i;
                }
            }
        }

        TEST( Parallel, ChunkResultsDoNotDependOnTheThreadCount )
        {
            // A sum of doubles depends on the order.
            std::vector<double> x( 200000 );
            for ( std::size_t i = 0; i < x.size(); ++i )
                x[ i ] = 1.0 / static_cast<double>( i + 1 ) * ( ( i % 3 ) ? 1.0 : -1e8 );
            auto sum = [ & ]( unsigned threads )
            {
                const auto parts = support::map_chunks<double>( x.size(), 1000, threads,
                                                                [ & ]( std::size_t b, std::size_t e )
                                                                {
                                                                    double s = 0;
                                                                    for ( std::size_t i = b; i < e; ++i ) s += x[ i ];
                                                                    return s;
                                                                } );
                double s = 0;
                for ( double p : parts ) s += p;
                return s;
            };
            const double ref = sum( 1 );
            for ( unsigned t : { 2u, 3u, 4u, 8u } ) EXPECT_EQ( sum( t ), ref ) << t;
        }

        TEST( Parallel, MapChunksKeepsTheChunkOrder )
        {
            for ( unsigned threads : { 1u, 4u } )
            {
                const auto r = support::map_chunks<std::size_t>( 1000, 64, threads,
                                                                 []( std::size_t b, std::size_t )
                                                                 {
                                                                     return b;
                                                                 } );
                ASSERT_EQ( r.size(), 16u );
                for ( std::size_t k = 0; k < r.size(); ++k ) EXPECT_EQ( r[ k ], 64 * k );
            }
        }

        TEST( Parallel, SortMatchesStdSort )
        {
            std::vector<std::uint64_t> v( 300000 );
            std::uint64_t x = 88172645463325252ull;
            for ( auto& y : v )
            {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                y = x % 100000; // many equal values
            }
            auto ref = v;
            std::sort( ref.begin(), ref.end() );
            for ( unsigned threads : { 1u, 2u, 4u } )
            {
                auto w = v;
                support::parallel_sort( w, std::less<>{}, threads, 1000 );
                EXPECT_EQ( w, ref ) << threads;
            }
        }

        TEST( Parallel, BucketSortMatchesStdSort )
        {
            // Buckets of very different sizes, and empty ones.
            constexpr std::size_t buckets = 5000;
            using value = std::array<std::uint32_t, 2>;
            std::vector<value> v( 100000 );
            std::uint64_t x = 88172645463325252ull;
            for ( auto& y : v )
            {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                const auto r = static_cast<std::uint32_t>( x % 70 );
                y = { r * r, static_cast<std::uint32_t>( x >> 40 ) };
            }
            auto ref = v;
            std::sort( ref.begin(), ref.end() );
            for ( unsigned threads : { 1u, 2u, 4u } )
            {
                auto w = v;
                const auto start = support::bucket_sort(
                    w, buckets,
                    []( const value& y )
                    {
                        return std::size_t{ y[ 0 ] };
                    },
                    std::less<>{}, threads );
                EXPECT_EQ( w, ref ) << threads;
                ASSERT_EQ( start.size(), buckets + 1 );
                for ( std::size_t k = 0; k <= buckets; ++k )
                {
                    const auto first =
                        std::lower_bound( ref.begin(), ref.end(), value{ static_cast<std::uint32_t>( k ), 0 } );
                    EXPECT_EQ( start[ k ], static_cast<std::size_t>( first - ref.begin() ) );
                }
            }
            std::vector<value> none;
            const auto start = support::bucket_sort(
                none, 3,
                []( const value& )
                {
                    return std::size_t{ 0 };
                },
                std::less<>{}, 2 );
            EXPECT_EQ( start, std::vector<std::size_t>( 4, 0 ) );
        }

        TEST( Parallel, TheLowestChunkExceptionIsRethrown )
        {
            for ( unsigned threads : { 1u, 4u } )
            {
                try
                {
                    support::parallel_for( 1000, 10, threads,
                                           []( std::size_t b, std::size_t )
                                           {
                                               if ( b >= 500 ) throw std::runtime_error( std::to_string( b ) );
                                           } );
                    FAIL() << "no exception";
                }
                catch ( const std::runtime_error& e )
                {
                    EXPECT_STREQ( e.what(), "500" );
                }
            }
        }

        TEST( Parallel, NestedCallsRunInline )
        {
            std::atomic<std::size_t> total{ 0 };
            support::parallel_for( 64, 1, 4,
                                   [ & ]( std::size_t, std::size_t )
                                   {
                                       support::parallel_for( 100, 10, 4,
                                                              [ & ]( std::size_t b, std::size_t e )
                                                              {
                                                                  total += e - b;
                                                              } );
                                   } );
            EXPECT_EQ( total.load(), 6400u );
        }

        TEST( Parallel, ConcurrentCallersFromApplicationThreads )
        {
            // While the pool is busy.
            std::vector<std::thread> callers;
            std::vector<std::uint64_t> sums( 4, 0 );
            for ( std::size_t c = 0; c < sums.size(); ++c )
            {
                callers.emplace_back(
                    [ &, c ]
                    {
                        for ( int rep = 0; rep < 20; ++rep )
                        {
                            const auto parts =
                                support::map_chunks<std::uint64_t>( 50000, 1000, 4,
                                                                    []( std::size_t b, std::size_t e )
                                                                    {
                                                                        std::uint64_t s = 0;
                                                                        for ( std::size_t i = b; i < e; ++i ) s += i;
                                                                        return s;
                                                                    } );
                            sums[ c ] = std::accumulate( parts.begin(), parts.end(), std::uint64_t{ 0 } );
                        }
                    } );
            }
            for ( auto& t : callers ) t.join();
            for ( auto s : sums ) EXPECT_EQ( s, 49999ull * 50000ull / 2 );
        }
    } // namespace
} // namespace tetramesh
