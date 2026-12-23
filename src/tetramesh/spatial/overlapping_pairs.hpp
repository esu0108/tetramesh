#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::spatial
{
    /// Calls f( i, j ) with i < j for the pairs of boxes that overlap.
    template <class F>
    void for_each_overlapping_pair( std::span<const geometry::bounding_box> boxes, F&& f )
    {
        std::vector<index_t> items( boxes.size() );
        std::iota( items.begin(), items.end(), index_t{ 0 } );
        const box_tree tree( std::move( items ), boxes );
        for ( std::size_t i = 0; i < boxes.size(); ++i )
            tree.traverse(
                [ & ]( const geometry::bounding_box& b )
                {
                    return b.overlaps( boxes[ i ] );
                },
                [ & ]( index_t j )
                {
                    if ( i < j && boxes[ j ].overlaps( boxes[ i ] ) ) f( static_cast<index_t>( i ), j );
                    return true;
                } );
    }
} // namespace tetramesh::spatial
