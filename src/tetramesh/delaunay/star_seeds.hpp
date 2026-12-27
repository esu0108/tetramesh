#pragma once
// Where a search for the tetrahedra around a vertex begins.

#include <tetramesh/index.hpp>

#include <cstddef>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    /// One tetrahedron at each vertex. Where bodies touch only at the vertex, the faces that
    /// contain it do not connect all of its tetrahedra: one of each connected part.
    class star_seeds
    {
    public:
        void clear( std::size_t vertices )
        {
            m_first.assign( vertices, invalid_index );
            m_others.clear();
        }
        void resize( std::size_t vertices ) { m_first.resize( vertices, invalid_index ); }

        /// invalid_index if v has no tetrahedra.
        [[nodiscard]] index_t first( index_t v ) const noexcept
        {
            return v < m_first.size() ? m_first[ v ] : invalid_index;
        }
        /// Those of the other parts.
        [[nodiscard]] std::span<const index_t> others( index_t v ) const
        {
            if ( m_others.empty() ) return {};
            const auto found = m_others.find( v );
            return found == m_others.end() ? std::span<const index_t>() : std::span<const index_t>( found->second );
        }

        void set( index_t v, index_t t ) { m_first[ v ] = t; }
        void add_part( index_t v, index_t t ) { m_others[ v ].push_back( t ); }

        /// After a change at v that created t; is_at( s ): whether s is still a tetrahedron at v.
        /// The changed tetrahedra all contain, or can be seen from, one point other than v. So
        /// they belong to one part, and no other one has lost its seed.
        template <typename F>
        void replace_lost( index_t v, index_t t, F&& is_at )
        {
            if ( v >= m_first.size() ) resize( std::size_t{ v } + 1 );
            const auto found = m_others.empty() ? m_others.end() : m_others.find( v );
            if ( found == m_others.end() )
            {
                m_first[ v ] = t;
                return;
            }
            if ( !is_at( m_first[ v ] ) ) m_first[ v ] = t;
            for ( index_t& s : found->second )
                if ( !is_at( s ) ) s = t;
        }

        /// new_id: per vertex, invalid_index if removed. Vertices with several parts keep theirs:
        /// they are input points.
        void rename( std::span<const index_t> new_id, std::size_t vertices )
        {
            std::vector<index_t> renamed( vertices, invalid_index );
            for ( std::size_t v = 0; v < new_id.size() && v < m_first.size(); ++v )
                if ( new_id[ v ] != invalid_index ) renamed[ new_id[ v ] ] = m_first[ v ];
            m_first = std::move( renamed );
        }

    private:
        std::vector<index_t> m_first;
        std::unordered_map<index_t, std::vector<index_t>> m_others;
    };
} // namespace tetramesh::delaunay
