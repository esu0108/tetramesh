#pragma once
// Shares the items of a work list among the regions of a round.

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/rounds/region_round.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::rounds
{
    /// The items of one region.
    class work_share
    {
    public:
        [[nodiscard]] std::size_t size() const noexcept { return m_items.size(); }
        /// How many of them the region can work on. The others cross its borders.
        [[nodiscard]] std::size_t owned() const noexcept { return m_owned_count; }

        /// Calls work( item ) for the items that the region can work on, in the order of the
        /// list. If that returns false, the item is left for another round.
        template <typename F>
        void run( F&& work )
        {
            for ( std::size_t i = 0; i < m_items.size(); ++i )
                if ( !m_owned[ i ] || !work( m_items[ i ] ) ) m_left.push_back( m_items[ i ] );
        }
        /// The items for another round, in the order of the list.
        [[nodiscard]] const std::vector<std::size_t>& left() const noexcept { return m_left; }

    private:
        template <typename Owned>
        friend std::vector<work_share> share_work( region_round&, std::span<const std::size_t>,
                                                   std::span<const geometry::point3d>, Owned&& );

        std::vector<std::size_t> m_items;
        // Per item. Only what a region owned at the start of the round may be read during it:
        // another region may change the rest at any time.
        std::vector<char> m_owned;
        std::size_t m_owned_count = 0;
        std::vector<std::size_t> m_left;
    };

    /// To be called before the round changes anything. places: that of each item, which
    /// decides about its region. owned( region, item ): whether the region can work on it.
    template <typename Owned>
    [[nodiscard]] std::vector<work_share> share_work( region_round& round, std::span<const std::size_t> items,
                                                      std::span<const geometry::point3d> places, Owned&& owned )
    {
        std::vector<work_share> shares( round.count() );
        for ( std::size_t i = 0; i < items.size(); ++i )
            shares[ round.region_of( places[ i ] ) ].m_items.push_back( items[ i ] );
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                work_share& share = shares[ k ];
                const round_region region = round.region( k );
                share.m_owned.reserve( share.size() );
                for ( const std::size_t item : share.m_items ) share.m_owned.push_back( owned( region, item ) ? 1 : 0 );
                share.m_owned_count =
                    static_cast<std::size_t>( std::count( share.m_owned.begin(), share.m_owned.end(), char{ 1 } ) );
            } );
        return shares;
    }

    /// The items that the regions left, in ascending order.
    [[nodiscard]] inline std::vector<std::size_t> left_items( std::span<const work_share> shares )
    {
        std::vector<std::size_t> all;
        for ( const work_share& share : shares ) all.insert( all.end(), share.left().begin(), share.left().end() );
        std::sort( all.begin(), all.end() );
        return all;
    }
} // namespace tetramesh::rounds
