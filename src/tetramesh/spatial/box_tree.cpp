#include "tetramesh/spatial/box_tree.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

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

        // The numbers of nodes of the trees for n and for n + 1 items: n / 2 items and the rest
        // go to the two children, which have at most two different sizes on each level. Known
        // beforehand, so that the subtrees can be built at the same time.
        std::array<std::size_t, 2> node_counts( std::size_t n )
        {
            if ( n < leaf_size ) return { 1, 1 };
            const auto [ half, more ] = node_counts( n / 2 ); // for n / 2 and n / 2 + 1 items
            if ( n % 2 == 1 ) return { 1 + half + more, 1 + more + more };
            return { n == leaf_size ? 1 : 1 + half + half, 1 + half + more };
        }
    } // namespace

    box_tree::box_tree( std::vector<index_t> items, std::span<const bounding_box> boxes, unsigned threads )
        : m_items( std::move( items ) )
    {
        if ( m_items.empty() ) return;
        m_nodes.resize( node_counts( m_items.size() )[ 0 ] );
        std::vector<std::size_t> inner;
        const std::vector<subtree> subtrees = split_upper_levels( boxes, threads, inner );
        support::parallel_for( subtrees.size(), 1, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( std::size_t k = begin; k < end; ++k ) build( boxes, subtrees[ k ] );
                               } );
        for ( std::size_t k = inner.size(); k-- > 0; ) set_inner_box( inner[ k ] );
    }

    std::vector<box_tree::subtree> box_tree::split_upper_levels( std::span<const bounding_box> boxes, unsigned threads,
                                                                 std::vector<std::size_t>& inner )
    {
        constexpr std::size_t enough = 64, min_items = 512;
        std::vector<subtree> level{ { 0, m_items.size(), 0 } };
        while ( level.size() < enough && level.front().last - level.front().first > min_items )
        {
            std::vector<subtree> next( 2 * level.size() );
            support::parallel_for( level.size(), 1, threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t k = begin; k < end; ++k )
                                       {
                                           const auto children = split( boxes, level[ k ] );
                                           std::copy( children.begin(), children.end(), &next[ 2 * k ] );
                                       }
                                   } );
            for ( const subtree& s : level ) inner.push_back( s.at );
            level = std::move( next );
        }
        return level;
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
            const std::size_t middle = first + ( last - first ) / 2; // as in split()
            const bool left = place < middle;
            at = left ? at + 1 : n.right;
            ( left ? last : first ) = middle;
        }
    }

    void box_tree::build( std::span<const bounding_box> boxes, const subtree& s )
    {
        if ( s.last - s.first <= leaf_size )
        {
            node& leaf = m_nodes[ s.at ];
            leaf.first = static_cast<index_t>( s.first );
            leaf.count = static_cast<index_t>( s.last - s.first );
            for ( std::size_t i = s.first; i < s.last; ++i ) leaf.box.include( boxes[ m_items[ i ] ] );
            return;
        }
        for ( const subtree& child : split( boxes, s ) ) build( boxes, child );
        set_inner_box( s.at );
    }

    std::array<box_tree::subtree, 2> box_tree::split( std::span<const bounding_box> boxes, const subtree& s )
    {
        const auto [ first, last, at ] = s;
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
                          [ & ]( index_t a, index_t b )
                          {
                              return center( boxes[ a ], axis ) < center( boxes[ b ], axis );
                          } );
        const std::size_t right = at + 1 + node_counts( middle - first )[ 0 ];
        m_nodes[ at ].right = right;
        return { { { first, middle, at + 1 }, { middle, last, right } } };
    }

    void box_tree::set_inner_box( std::size_t at )
    {
        node& inner = m_nodes[ at ];
        inner.box.include( m_nodes[ at + 1 ].box );
        inner.box.include( m_nodes[ inner.right ].box );
    }
} // namespace tetramesh::spatial
