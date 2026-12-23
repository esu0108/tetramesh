#pragma once
// The points on each input segment, in order.

#include "tetramesh/editing/constraints.hpp"

#include <cstdint>
#include <iterator>
#include <map>
#include <unordered_map>

namespace tetramesh::refine
{
    using namespace editing;

    /// The vertex at segment[ 0 ] + t ( segment[ 1 ] - segment[ 0 ] ).
    struct chain_point
    {
        input_segment segment;
        double t;
        index_t v;
    };

    struct segment_chain
    {
        input_segment segment{ invalid_index, invalid_index };
        std::map<double, index_t> points; ///< parameter -> vertex

        /// The subsegment around t.
        [[nodiscard]] std::uint64_t subsegment_at( double t ) const
        {
            auto high = points.upper_bound( t );
            if ( high == points.end() ) --high;
            if ( high == points.begin() ) ++high;
            return edge_key( std::prev( high )->second, high->second );
        }
    };

    class segment_chains
    {
    public:
        void add( const chain_point& p )
        {
            segment_chain& c = m_chains[ edge_key( p.segment[ 0 ], p.segment[ 1 ] ) ];
            c.segment = p.segment;
            c.points[ p.t ] = p.v;
        }
        /// The chain of the segment ab; nullptr if there is none.
        [[nodiscard]] const segment_chain* find( index_t a, index_t b ) const
        {
            const auto it = m_chains.find( edge_key( a, b ) );
            return it == m_chains.end() ? nullptr : &it->second;
        }

    private:
        std::unordered_map<std::uint64_t, segment_chain> m_chains;
    };
} // namespace tetramesh::refine
