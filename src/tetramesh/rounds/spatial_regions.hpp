#pragma once
// Boxes with equal shares of the given points, by recursive splits at the median.
// `root_rank` chooses the axis of the first split (0: the longest extent), so that rounds
// can differ.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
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
        spatial_regions( std::span<const geometry::point3d> points, std::size_t count, std::size_t root_rank,
                         unsigned threads )
        {
            build( points, count, root_rank, threads );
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

        /// The box of a region; infinite where it has no neighbor.
        [[nodiscard]] geometry::bounding_box bounds( region_id region ) const
        {
            geometry::bounding_box box = geometry::bounding_box::unbounded();
            // The regions of the second child follow those of the first one.
            for ( std::uint32_t n = 0; m_tree[ n ].region == no_region; )
            {
                const node& at = m_tree[ n ];
                const bool second = region >= at.second_first;
                ( second ? box.lo : box.hi )[ at.axis ] = at.value;
                n = at.child[ second ? 1 : 0 ];
            }
            return box;
        }

    private:
        struct node
        {
            std::size_t axis = 0;
            double value = 0;
            std::array<std::uint32_t, 2> child{};
            std::size_t second_first = 0; ///< the first region of the second child
            region_id region = no_region; ///< of a leaf
        };

        // A node that gets the points ids[ begin, end ) and `count` regions from `first` on.
        struct part
        {
            std::uint32_t node = 0;
            std::size_t begin = 0, end = 0;
            std::size_t first = 0, count = 1;
        };

        // Makes the node of the part; true if it is to have children. rank: that of the extent
        // along the axis.
        bool split( std::span<const geometry::point3d> points, std::vector<std::size_t>& ids, const part& p,
                    std::size_t rank )
        {
            node& n = m_tree[ p.node ];
            if ( p.count <= 1 || p.end - p.begin < 2 )
            {
                n.region = static_cast<region_id>( p.first );
                return false;
            }
            geometry::bounding_box box;
            for ( std::size_t j = p.begin; j < p.end; ++j ) box.include( points[ ids[ j ] ] );
            std::array<std::pair<double, std::size_t>, 3> ext{};
            for ( std::size_t k = 0; k < 3; ++k ) ext[ k ] = { box.hi[ k ] - box.lo[ k ], k };
            std::sort( ext.begin(), ext.end(),
                       []( const auto& u, const auto& v )
                       {
                           return u.first > v.first || ( u.first == v.first && u.second < v.second );
                       } );
            n.axis = ext[ rank ].second;
            const auto coord = [ &points, axis = n.axis ]( std::size_t j )
            {
                return points[ j ][ axis ];
            };
            const auto at = [ &ids ]( std::size_t j )
            {
                return ids.begin() + static_cast<std::ptrdiff_t>( j );
            };
            const std::size_t m = middle( p );
            std::nth_element( at( p.begin ), at( m ), at( p.end ),
                              [ & ]( std::size_t u, std::size_t v )
                              {
                                  return coord( u ) < coord( v ) || ( coord( u ) == coord( v ) && u < v );
                              } );
            n.value = coord( ids[ m ] );
            n.second_first = p.first + p.count / 2;
            return true;
        }

        // Where the second child begins.
        static std::size_t middle( const part& p ) { return p.begin + ( p.end - p.begin ) * ( p.count / 2 ) / p.count; }

        // Level by level, the nodes of each in parallel.
        void build( std::span<const geometry::point3d> points, std::size_t count, std::size_t root_rank,
                    unsigned threads )
        {
            std::vector<std::size_t> ids( points.size() );
            std::iota( ids.begin(), ids.end(), std::size_t{ 0 } );
            m_tree.resize( 1 );
            std::vector<part> level{ { 0, 0, ids.size(), 0, std::max<std::size_t>( count, 1 ) } };
            for ( std::size_t rank = root_rank % 3; !level.empty(); rank = 0 )
            {
                std::vector<char> has_children( level.size(), 0 );
                support::parallel_for( level.size(), 1, threads,
                                       [ & ]( std::size_t begin, std::size_t end )
                                       {
                                           for ( std::size_t k = begin; k < end; ++k )
                                               has_children[ k ] = split( points, ids, level[ k ], rank );
                                       } );
                std::vector<part> next;
                for ( std::size_t k = 0; k < level.size(); ++k )
                {
                    if ( !has_children[ k ] ) continue;
                    const part& p = level[ k ];
                    const auto child = static_cast<std::uint32_t>( m_tree.size() );
                    m_tree[ p.node ].child = { child, child + 1 };
                    m_tree.resize( m_tree.size() + 2 );
                    const std::size_t m = middle( p ), left = p.count / 2;
                    next.push_back( { child, p.begin, m, p.first, left } );
                    next.push_back( { child + 1, m, p.end, p.first + left, p.count - left } );
                }
                level = std::move( next );
            }
        }

        std::vector<node> m_tree;
    };
} // namespace tetramesh::rounds
