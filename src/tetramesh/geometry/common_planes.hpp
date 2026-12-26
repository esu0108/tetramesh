#pragma once

#include <tetramesh/index.hpp>

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::geometry
{
    /// A plane that points are meant to lie in, although rounding moved them slightly.
    struct common_plane
    {
        std::vector<index_t> points;
        double deviation = 0; ///< the largest distance of one of them from the plane
    };

    /// The common planes of input points. Where a point should be is only known up to the
    /// deviation of its planes. With them, the predicates of a point_store take a sign as 0 if
    /// moving each point by its error can change it.
    class common_planes
    {
    public:
        common_planes() = default;
        common_planes( std::size_t point_count, std::span<const common_plane> planes )
            : m_begin( point_count + 1, 0 ), m_errors( point_count, 0.0 )
        {
            for ( const common_plane& plane : planes )
            {
                m_largest_error = std::max( m_largest_error, plane.deviation );
                for ( const index_t v : plane.points )
                {
                    ++m_begin[ std::size_t{ v } + 1 ];
                    m_errors[ v ] = std::max( m_errors[ v ], plane.deviation );
                }
            }
            for ( std::size_t v = 0; v < point_count; ++v ) m_begin[ v + 1 ] += m_begin[ v ];
            m_planes.resize( m_begin.back() );
            std::vector<std::size_t> next = m_begin;
            for ( std::size_t p = 0; p < planes.size(); ++p )
                for ( const index_t v : planes[ p ].points ) m_planes[ next[ v ]++ ] = static_cast<index_t>( p );
        }

        // Points that were added have no planes here, and no error.

        /// How far point v can be from where it should be: the largest deviation of its planes.
        [[nodiscard]] double error( index_t v ) const noexcept { return v < m_errors.size() ? m_errors[ v ] : 0.0; }
        [[nodiscard]] double largest_error() const noexcept { return m_largest_error; }
        /// The planes of point v, sorted.
        [[nodiscard]] std::span<const index_t> at( index_t v ) const noexcept
        {
            if ( v >= m_errors.size() ) return {};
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
        std::vector<double> m_errors; // per point
        double m_largest_error = 0;
    };
} // namespace tetramesh::geometry
