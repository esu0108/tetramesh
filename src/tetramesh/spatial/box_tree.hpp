#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/distance.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::spatial
{
    /// A tree of bounding boxes.
    class box_tree
    {
    public:
        box_tree() = default;
        /// Of the items i in `items`, with the boxes boxes[ i ].
        box_tree( std::vector<index_t> items, std::span<const geometry::bounding_box> boxes );

        /// Calls visit( item ) for the items in the leaves whose box, and those of the nodes
        /// above, enter( box ) accepts. visit returns whether to go on.
        template <class Enter, class Visit>
        void traverse( Enter&& enter, Visit&& visit ) const
        {
            if ( m_nodes.empty() ) return;
            std::array<std::size_t, max_depth> stack{};
            std::size_t depth = 0;
            stack[ depth++ ] = 0;
            while ( depth > 0 )
            {
                const std::size_t at = stack[ --depth ];
                const node& n = m_nodes[ at ];
                if ( !enter( n.box ) ) continue;
                if ( n.count == 0 )
                {
                    stack[ depth++ ] = n.right;
                    stack[ depth++ ] = at + 1;
                    continue;
                }
                for ( std::size_t i = n.first; i < std::size_t{ n.first } + n.count; ++i )
                    if ( !visit( m_items[ i ] ) ) return;
            }
        }

        /// The smallest distance2( item ), or limit2 if that is smaller. distance2 must not
        /// be below the squared distance from p to the box of the item.
        template <class Distance2>
        [[nodiscard]] double nearest( const geometry::point3d& p, double limit2, Distance2&& distance2 ) const
        {
            if ( m_nodes.empty() ) return limit2;
            struct entry
            {
                std::size_t node;
                double distance2;
            };
            std::array<entry, max_depth> stack{};
            std::size_t depth = 0;
            const auto push = [ & ]( std::size_t at )
            {
                stack[ depth++ ] = { at, geometry::box_distance2( p, m_nodes[ at ].box ) };
            };
            push( 0 );
            while ( depth > 0 )
            {
                const entry e = stack[ --depth ];
                if ( !( e.distance2 < limit2 ) ) continue;
                const node& n = m_nodes[ e.node ];
                if ( n.count == 0 )
                {
                    push( n.right );
                    push( e.node + 1 );
                    if ( stack[ depth - 1 ].distance2 > stack[ depth - 2 ].distance2 )
                        std::swap( stack[ depth - 1 ], stack[ depth - 2 ] ); // the nearer one first
                    continue;
                }
                for ( std::size_t i = n.first; i < std::size_t{ n.first } + n.count; ++i )
                    limit2 = std::min( limit2, distance2( m_items[ i ] ) );
            }
            return limit2;
        }

    private:
        // Halving 2^32 items gives at most 32 levels.
        static constexpr std::size_t max_depth = 40;

        // The left child of an inner node is the next node.
        struct node
        {
            geometry::bounding_box box;
            index_t first{ 0 }; // leaf: range in m_items
            index_t count{ 0 }; // 0: inner node
            std::size_t right{ 0 };
        };

        void build( std::span<const geometry::bounding_box> boxes, std::size_t first, std::size_t last );

        std::vector<index_t> m_items;
        std::vector<node> m_nodes;
    };
} // namespace tetramesh::spatial
