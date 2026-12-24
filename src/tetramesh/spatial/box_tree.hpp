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

        /// Makes the boxes of the item and of the nodes above it include `box`. The item must be
        /// in the tree.
        void extend( index_t item, const geometry::bounding_box& box );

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

        struct nearest_item
        {
            double distance2;
            index_t item; ///< the smallest of several; invalid_index: none below the limit
        };

        /// The item with the smallest distance2( item ) below limit2. distance2 must not be
        /// below the squared distance from p to the box of the item, up to rounding.
        template <class Distance2>
        [[nodiscard]] nearest_item nearest( const geometry::point3d& p, double limit2, Distance2&& distance2 ) const
        {
            nearest_item best{ limit2, invalid_index };
            if ( m_nodes.empty() ) return best;
            struct entry
            {
                std::size_t node;
                double distance2;
            };
            std::array<entry, max_depth> stack{};
            std::size_t depth = 0;
            const auto push = [ & ]( std::size_t at )
            {
                // Less than the rounding of the distances: boxes at the same distance count.
                constexpr double rounding = 1 - 1e-14;
                stack[ depth++ ] = { at, rounding * geometry::box_distance2( p, m_nodes[ at ].box ) };
            };
            push( 0 );
            while ( depth > 0 )
            {
                const entry e = stack[ --depth ];
                if ( e.distance2 > best.distance2 ) continue;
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
                {
                    const index_t item = m_items[ i ];
                    const double d = distance2( item );
                    if ( d < best.distance2 ||
                         ( d == best.distance2 && item < best.item && best.item != invalid_index ) )
                        best = { d, item };
                }
            }
            return best;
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
        std::vector<index_t> m_places; ///< of each item in m_items; empty until extend()
        std::vector<node> m_nodes;
    };
} // namespace tetramesh::spatial
