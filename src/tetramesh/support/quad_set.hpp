#pragma once
// Set of tetrahedra by their sorted vertices. invalid_index marks an empty slot.

#include "tetramesh/support/flat_hash_map.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh::support
{
    class quad_set
    {
    public:
        using key = std::array<index_t, 4>;

        [[nodiscard]] bool contains( const key& k ) const noexcept
        {
            if ( m_slots.empty() ) return false;
            for ( std::size_t i = hash( k ) & mask();; i = ( i + 1 ) & mask() )
            {
                if ( m_slots[ i ][ 0 ] == invalid_index ) return false;
                if ( m_slots[ i ] == k ) return true;
            }
        }
        void insert( const key& k )
        {
            if ( 4 * ( m_size + 1 ) > 3 * m_slots.size() ) grow();
            for ( std::size_t i = hash( k ) & mask();; i = ( i + 1 ) & mask() )
            {
                if ( m_slots[ i ] == k ) return;
                if ( m_slots[ i ][ 0 ] == invalid_index )
                {
                    m_slots[ i ] = k;
                    ++m_size;
                    return;
                }
            }
        }
        void insert( const quad_set& other )
        {
            for ( const key& k : other.m_slots )
                if ( k[ 0 ] != invalid_index ) insert( k );
        }

    private:
        static std::size_t hash( const key& v ) noexcept
        {
            std::uint64_t h = v[ 0 ];
            for ( std::size_t i = 1; i < 4; ++i ) h = h * 0x9E3779B97F4A7C15ull ^ v[ i ];
            return mix_hash{}( h );
        }
        std::size_t mask() const noexcept { return m_slots.size() - 1; }
        void grow()
        {
            const key empty{ invalid_index, invalid_index, invalid_index, invalid_index };
            std::vector<key> old( m_slots.empty() ? 16 : 2 * m_slots.size(), empty );
            old.swap( m_slots );
            m_size = 0;
            for ( const key& k : old )
                if ( k[ 0 ] != invalid_index ) insert( k );
        }

        std::vector<key> m_slots;
        std::size_t m_size = 0;
    };
} // namespace tetramesh::support
