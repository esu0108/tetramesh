#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <numeric>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    /// The points closer to a segment than its radius, for many segments. A segment of length
    /// 0 gives a ball.
    class capsule_set
    {
    public:
        struct capsule
        {
            geometry::point3d a, b;
            double radius;
        };

        capsule_set() = default;
        explicit capsule_set( std::vector<capsule> capsules, unsigned threads = 1 )
            : m_capsules( std::move( capsules ) )
        {
            std::vector<geometry::bounding_box> boxes( m_capsules.size() );
            for ( std::size_t i = 0; i < boxes.size(); ++i )
            {
                const auto& [ a, b, radius ] = m_capsules[ i ];
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    boxes[ i ].lo[ k ] = std::min( a[ k ], b[ k ] ) - radius;
                    boxes[ i ].hi[ k ] = std::max( a[ k ], b[ k ] ) + radius;
                }
            }
            std::vector<index_t> items( m_capsules.size() );
            std::iota( items.begin(), items.end(), index_t{ 0 } );
            m_tree = spatial::box_tree( std::move( items ), boxes, threads );
        }

        [[nodiscard]] bool empty() const noexcept { return m_capsules.empty(); }

        [[nodiscard]] bool contains( const geometry::point3d& p ) const
        {
            bool found = false;
            for_each_at( p,
                         [ & ]( const capsule& )
                         {
                             found = true;
                             return false;
                         } );
            return found;
        }

        /// The largest radius of the capsules that contain p; 0 if there are none.
        [[nodiscard]] double largest_radius( const geometry::point3d& p ) const
        {
            double radius = 0;
            for_each_at( p,
                         [ & ]( const capsule& c )
                         {
                             radius = std::max( radius, c.radius );
                             return true;
                         } );
            return radius;
        }

    private:
        // Calls f for the capsules that contain p until it returns false.
        template <typename F>
        void for_each_at( const geometry::point3d& p, F&& f ) const
        {
            m_tree.traverse(
                [ & ]( const geometry::bounding_box& box )
                {
                    return box.contains( p );
                },
                [ & ]( index_t i )
                {
                    const capsule& c = m_capsules[ i ];
                    const bool inside = geometry::segment_distance2( p, c.a, c.b ) < c.radius * c.radius;
                    return !inside || f( c );
                } );
        }

        std::vector<capsule> m_capsules;
        spatial::box_tree m_tree;
    };
} // namespace tetramesh::refine
