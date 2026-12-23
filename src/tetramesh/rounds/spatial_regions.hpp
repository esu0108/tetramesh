#pragma once
// Boxes with equal shares of the given points, by recursive splits at the median.
// `root_rank` chooses the axis of the first split (0: the longest extent), so that rounds
// can differ.

#include "tetramesh/geometry/bounding_box.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::rounds
{
    using region_id = std::uint16_t;
    inline constexpr region_id no_region = std::numeric_limits<region_id>::max();

    class spatial_regions
    {
    public:
        spatial_regions( std::span<const geometry::point3d> points, std::size_t count, std::size_t root_rank )
        {
            std::vector<std::size_t> ids( points.size() );
            for ( std::size_t j = 0; j < ids.size(); ++j ) ids[ j ] = j;
            split( points, ids, 0, ids.size(), 0, std::max<std::size_t>( count, 1 ), root_rank, true );
        }

        [[nodiscard]] region_id region_of( const geometry::point3d& p ) const noexcept
        {
            std::uint32_t n = 0;
            while ( m_tree[ n ].region == no_region )
            {
                const double x = p[ m_tree[ n ].axis ];
                n = m_tree[ n ].child[ x < m_tree[ n ].value ? 0 : 1 ];
            }
            return m_tree[ n ].region;
        }

    private:
        struct node
        {
            std::size_t axis = 0;
            double value = 0;
            std::array<std::uint32_t, 2> child{};
            region_id region = no_region; ///< of a leaf
        };

        // Splits ids[ b, e ) into `count` regions, numbered from `first`.
        std::uint32_t split( std::span<const geometry::point3d> points, std::vector<std::size_t>& ids, std::size_t b,
                             std::size_t e, std::size_t first, std::size_t count, std::size_t root_rank, bool root )
        {
            const auto self = static_cast<std::uint32_t>( m_tree.size() );
            m_tree.push_back( {} );
            if ( count <= 1 || e - b < 2 )
            {
                m_tree[ self ].region = static_cast<region_id>( first );
                return self;
            }
            geometry::bounding_box box;
            for ( std::size_t j = b; j < e; ++j ) box.include( points[ ids[ j ] ] );
            std::array<std::pair<double, std::size_t>, 3> ext{};
            for ( std::size_t k = 0; k < 3; ++k ) ext[ k ] = { box.hi[ k ] - box.lo[ k ], k };
            std::sort( ext.begin(), ext.end(),
                       []( const auto& u, const auto& v )
                       {
                           return u.first > v.first || ( u.first == v.first && u.second < v.second );
                       } );
            const std::size_t axis = ext[ root ? root_rank % 3 : 0 ].second;
            auto coord = [ &points, axis ]( std::size_t j )
            {
                return points[ j ][ axis ];
            };
            const std::size_t left = count / 2;
            const std::size_t m = b + ( e - b ) * left / count;
            std::nth_element( ids.begin() + static_cast<std::ptrdiff_t>( b ),
                              ids.begin() + static_cast<std::ptrdiff_t>( m ),
                              ids.begin() + static_cast<std::ptrdiff_t>( e ),
                              [ & ]( std::size_t u, std::size_t v )
                              {
                                  return coord( u ) < coord( v ) || ( coord( u ) == coord( v ) && u < v );
                              } );
            m_tree[ self ].axis = axis;
            m_tree[ self ].value = coord( ids[ m ] );
            const std::uint32_t l = split( points, ids, b, m, first, left, root_rank, false );
            const std::uint32_t r = split( points, ids, m, e, first + left, count - left, root_rank, false );
            m_tree[ self ].child = { l, r };
            return self;
        }

        std::vector<node> m_tree;
    };
} // namespace tetramesh::rounds
