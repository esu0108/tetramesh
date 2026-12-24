#pragma once

#include <tetramesh/index.hpp>

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::geometry
{
    /// Planes that input points are meant to lie in, although rounding moved them slightly.
    /// With them, the predicates of a point_store take a sign as 0 if moving the points by
    /// the sign tolerance can change it.
    class common_planes
    {
    public:
        common_planes() = default;
        /// planes: the points of each plane.
        common_planes( std::size_t point_count, std::span<const std::vector<index_t>> planes, double sign_tolerance )
            : m_begin( point_count + 1, 0 ), m_sign_tolerance( sign_tolerance )
        {
            for ( const auto& points : planes )
                for ( const index_t v : points ) ++m_begin[ std::size_t{ v } + 1 ];
            for ( std::size_t v = 0; v < point_count; ++v ) m_begin[ v + 1 ] += m_begin[ v ];
            m_planes.resize( m_begin.back() );
            std::vector<std::size_t> next = m_begin;
            for ( std::size_t p = 0; p < planes.size(); ++p )
                for ( const index_t v : planes[ p ] ) m_planes[ next[ v ]++ ] = static_cast<index_t>( p );
        }

        /// A distance. No point is farther from its planes, up to rounding.
        [[nodiscard]] double sign_tolerance() const noexcept { return m_sign_tolerance; }
        /// Those of input point v, sorted.
        [[nodiscard]] std::span<const index_t> at( index_t v ) const noexcept
        {
            return { m_planes.data() + m_begin[ v ], m_begin[ v + 1 ] - m_begin[ v ] };
        }
        [[nodiscard]] bool contains( index_t plane, index_t v ) const noexcept
        {
            const auto planes = at( v );
            return std::find( planes.begin(), planes.end(), plane ) != planes.end();
        }

    private:
        std::vector<std::size_t> m_begin; // per point: where its planes begin in m_planes
        std::vector<index_t> m_planes;
        double m_sign_tolerance = 0;
    };
} // namespace tetramesh::geometry
