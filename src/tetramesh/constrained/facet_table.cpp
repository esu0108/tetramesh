#include "tetramesh/constrained/facet_table.hpp"

#include <algorithm>
#include <numeric>

namespace tetramesh::constrained
{
    using support::directed_edge_key;
    using support::edge_key;

    facet_table::facet_table( std::span<const index_t> triangles, std::span<const index_t> facet_of_triangle,
                              std::span<const segment_chain> chains )
        : m_triangles( triangles ), m_names( facet_of_triangle ), m_chains( chains ), m_order( triangles.size() / 3 )
    {
        std::iota( m_order.begin(), m_order.end(), index_t{ 0 } );
        std::ranges::stable_sort( m_order, {},
                                  [ this ]( index_t t )
                                  {
                                      return name_at( t );
                                  } );
        for ( std::size_t i = 0; i < m_order.size(); ++i )
            if ( i == 0 || name_at( m_order[ i ] ) != name_at( m_order[ i - 1 ] ) ) m_starts.push_back( i );
        m_starts.push_back( m_order.size() );
        m_chain_of_edge.reserve( chains.size() );
        for ( std::size_t c = 0; c < chains.size(); ++c )
            m_chain_of_edge.emplace( edge_key( chains[ c ].seg.a, chains[ c ].seg.b ), c );
    }

    bool facet_table::are_closed() const
    {
        support::edge_hash_map<std::size_t> open; // directed edge -> facet
        for ( std::size_t f = 0; f < size(); ++f )
            for ( const index_t t : triangles_of( f ) )
            {
                const triple v = corners( t );
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const index_t a = v[ e ], b = v[ ( e + 1 ) % 3 ];
                    if ( chain_at( a, b ) != nullptr ) continue;
                    const auto it = open.find( directed_edge_key( b, a ) );
                    if ( it == open.end() )
                        open.emplace( directed_edge_key( a, b ), f );
                    else if ( it->second != f )
                        return false;
                    else
                        open.erase( it );
                }
            }
        return open.empty();
    }
} // namespace tetramesh::constrained
