// Random operations compared with std::unordered_map.

#include "tetramesh/support/flat_hash_map.hpp"

#include <gtest/gtest.h>

#include <cstdint>
#include <map>
#include <random>
#include <unordered_map>

namespace tetramesh
{
    namespace
    {
        // All near the end of the table, so that the runs wrap around.
        struct poor_hash
        {
            std::size_t operator()( std::uint64_t x ) const noexcept
            {
                return static_cast<std::size_t>( -8 ) + static_cast<std::size_t>( x % 7 );
            }
        };

        template <class Hash>
        void random_operations( unsigned seed, std::uint64_t key_range )
        {
            support::flat_hash_map<std::uint64_t, int, Hash> m;
            std::unordered_map<std::uint64_t, int> ref;
            std::mt19937_64 rng( seed );
            std::uniform_int_distribution<std::uint64_t> key( 0, key_range );
            std::uniform_int_distribution<int> op( 0, 9 );
            for ( int it = 0; it < 20000; ++it )
            {
                const std::uint64_t k = key( rng );
                switch ( op( rng ) )
                {
                case 0:
                case 1:
                case 2:
                {
                    const auto [ pos, inserted ] = m.emplace( k, it );
                    const auto r = ref.emplace( k, it );
                    ASSERT_EQ( inserted, r.second );
                    ASSERT_EQ( pos->second, r.first->second );
                    break;
                }
                case 3:
                    m[ k ] = -it;
                    ref[ k ] = -it;
                    break;
                case 4:
                case 5:
                case 6:
                    ASSERT_EQ( m.erase( k ), ref.erase( k ) ) << "it=" << it;
                    break;
                default:
                {
                    auto f = m.find( k );
                    auto r = ref.find( k );
                    ASSERT_EQ( f == m.end(), r == ref.end() ) << "it=" << it;
                    if ( r != ref.end() )
                    {
                        ASSERT_EQ( f->second, r->second );
                        ASSERT_EQ( m.at( k ), r->second );
                    }
                    ASSERT_EQ( m.count( k ), ref.count( k ) );
                }
                }
                ASSERT_EQ( m.size(), ref.size() );
                if ( it % 1000 == 0 )
                {
                    std::map<std::uint64_t, int> a( ref.begin(), ref.end() ), b;
                    for ( const auto& [ kk, v ] : m ) ASSERT_TRUE( b.emplace( kk, v ).second );
                    ASSERT_EQ( a, b );
                }
            }
        }

        TEST( FlatHashMap, MatchesUnorderedMapWithAGoodHash )
        {
            random_operations<support::mix_hash>( 1, 3000 );
        }

        TEST( FlatHashMap, MatchesUnorderedMapWithAPoorHash )
        {
            random_operations<poor_hash>( 2, 200 );
        }

        TEST( FlatHashMap, AtThrowsForMissingKeys )
        {
            support::flat_hash_map<std::uint64_t, int, support::mix_hash> m;
            EXPECT_THROW( ( void )m.at( 5 ), std::out_of_range );
            m[ 5 ] = 1;
            EXPECT_EQ( m.at( 5 ), 1 );
        }

        TEST( FlatHashSet, KeepsEachKeyOnce )
        {
            support::flat_hash_set<std::uint64_t, support::mix_hash> set;
            EXPECT_FALSE( set.contains( 7 ) );
            for ( std::uint64_t k = 0; k < 100; ++k ) EXPECT_TRUE( set.insert( k * k ) );
            for ( std::uint64_t k = 0; k < 100; ++k ) EXPECT_FALSE( set.insert( k * k ) );
            EXPECT_EQ( set.size(), 100u );
            EXPECT_TRUE( set.contains( 81 ) );
            EXPECT_FALSE( set.contains( 82 ) );
        }
    } // namespace
} // namespace tetramesh
