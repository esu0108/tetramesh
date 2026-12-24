#include "tetramesh/spatial/box_tree.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>

namespace tetramesh::spatial
{
    using geometry::bounding_box;

    namespace
    {
        constexpr std::size_t leaf_size = 4;

        double center( const bounding_box& box, std::size_t axis )
        {
            return 0.5 * box.lo[ axis ] + 0.5 * box.hi[ axis ];
        }
    } // namespace

    box_tree::box_tree( std::vector<index_t> items, std::span<const bounding_box> boxes )
        : m_items( std::move( items ) )
    {
        if ( m_items.empty() ) return;
        m_nodes.reserve( m_items.size() );
        build( boxes, 0, m_items.size() );
        m_nodes.shrink_to_fit();
    }

    void box_tree::extend( index_t item, const bounding_box& box )
    {
        if ( m_places.empty() )
        {
            m_places.resize( std::size_t{ *std::ranges::max_element( m_items ) } + 1, invalid_index );
            for ( std::size_t i = 0; i < m_items.size(); ++i ) m_places[ m_items[ i ] ] = static_cast<index_t>( i );
        }
        const std::size_t place = m_places[ item ];
        std::size_t at = 0, first = 0, last = m_items.size();
        for ( ;; )
        {
            node& n = m_nodes[ at ];
            n.box.include( box );
            if ( n.count > 0 ) return;
            const std::size_t middle = first + ( last - first ) / 2; // as in build()
            const bool left = place < middle;
            at = left ? at + 1 : n.right;
            ( left ? last : first ) = middle;
        }
    }

    void box_tree::build( std::span<const bounding_box> boxes, std::size_t first, std::size_t last )
    {
        const std::size_t at = m_nodes.size();
        m_nodes.emplace_back();
        if ( last - first <= leaf_size )
        {
            node& leaf = m_nodes[ at ];
            leaf.first = static_cast<index_t>( first );
            leaf.count = static_cast<index_t>( last - first );
            for ( std::size_t i = first; i < last; ++i ) leaf.box.include( boxes[ m_items[ i ] ] );
            return;
        }
        bounding_box spread; // of the centers
        for ( std::size_t i = first; i < last; ++i )
        {
            const bounding_box& b = boxes[ m_items[ i ] ];
            spread.include( geometry::point3d{ center( b, 0 ), center( b, 1 ), center( b, 2 ) } );
        }
        std::size_t axis = 0;
        for ( std::size_t k = 1; k < 3; ++k )
            if ( spread.hi[ k ] - spread.lo[ k ] > spread.hi[ axis ] - spread.lo[ axis ] ) axis = k;
        const std::size_t middle = first + ( last - first ) / 2;
        const auto item = [ this ]( std::size_t i )
        {
            return m_items.begin() + static_cast<std::ptrdiff_t>( i );
        };
        std::nth_element( item( first ), item( middle ), item( last ),
                          [ & ]( index_t s, index_t t )
                          {
                              return center( boxes[ s ], axis ) < center( boxes[ t ], axis );
                          } );
        build( boxes, first, middle );
        const std::size_t right = m_nodes.size();
        build( boxes, middle, last );
        node& inner = m_nodes[ at ];
        inner.right = right;
        inner.box.include( m_nodes[ at + 1 ].box );
        inner.box.include( m_nodes[ right ].box );
    }
} // namespace tetramesh::spatial
