#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/support/parallel.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::spatial
{
    using index_pair = std::array<index_t, 2>;

    /// The pairs i < j of boxes that overlap and for which accept( i, j ) is true, in the order
    /// of i. Any thread can call accept.
    template <class Accept>
    [[nodiscard]] std::vector<index_pair> overlapping_pairs( std::span<const geometry::bounding_box> boxes,
                                                             unsigned threads, Accept&& accept )
    {
        std::vector<index_t> items( boxes.size() );
        std::iota( items.begin(), items.end(), index_t{ 0 } );
        const box_tree tree( std::move( items ), boxes, threads );
        const auto parts = support::map_chunks<std::vector<index_pair>>(
            boxes.size(), 256, threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                std::vector<index_pair> part;
                for ( std::size_t i = begin; i < end; ++i )
                    tree.traverse(
                        [ & ]( const geometry::bounding_box& b )
                        {
                            return b.overlaps( boxes[ i ] );
                        },
                        [ & ]( index_t j )
                        {
                            const auto id = static_cast<index_t>( i );
                            if ( id < j && boxes[ j ].overlaps( boxes[ i ] ) && accept( id, j ) )
                                part.push_back( { id, j } );
                            return true;
                        } );
                return part;
            } );
        std::vector<index_pair> pairs;
        for ( const auto& part : parts ) pairs.insert( pairs.end(), part.begin(), part.end() );
        return pairs;
    }
} // namespace tetramesh::spatial
