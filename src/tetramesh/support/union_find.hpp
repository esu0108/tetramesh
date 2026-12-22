#pragma once

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <vector>

namespace tetramesh::support
{
    /// Disjoint sets of 0 .. n - 1, each named by its smallest element.
    class union_find
    {
    public:
        union_find() = default;
        explicit union_find( std::size_t n ) : m_parent( n )
        {
            std::iota( m_parent.begin(), m_parent.end(), std::size_t{ 0 } );
        }
        [[nodiscard]] std::size_t size() const noexcept { return m_parent.size(); }
        void clear() noexcept { m_parent.clear(); }
        /// A new element, in a set of its own.
        void add() { m_parent.push_back( m_parent.size() ); }
        [[nodiscard]] std::size_t find( std::size_t x )
        {
            while ( m_parent[ x ] != x ) x = m_parent[ x ] = m_parent[ m_parent[ x ] ];
            return x;
        }
        void unite( std::size_t x, std::size_t y )
        {
            x = find( x );
            y = find( y );
            m_parent[ std::max( x, y ) ] = std::min( x, y );
        }

    private:
        std::vector<std::size_t> m_parent;
    };
} // namespace tetramesh::support
