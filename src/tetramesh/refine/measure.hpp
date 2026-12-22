#pragma once
// Measures lengths and shapes against a target: none, a size field or a metric.

#include "tetramesh/quality_internal.hpp"
#include "tetramesh/refine/metric.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <tetramesh/sizing.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace tetramesh::refine
{
    class target_measure
    {
    public:
        /// No lengths; Euclidean shapes.
        target_measure() = default;

        /// Lengths over h; nullptr: no lengths.
        explicit target_measure( const size_field* size ) noexcept : m_size( size ) {}

        /// Lengths in the metric over max_length; shapes in the space that the metric at
        /// the centroid makes Euclidean.
        target_measure( const metric_ref& metric, double max_length ) noexcept
            : m_metric( &metric ), m_max_length( max_length )
        {
        }

        bool has_lengths() const noexcept { return m_size != nullptr || m_metric != nullptr; }
        bool is_metric() const noexcept { return m_metric != nullptr; }

        /// 1: on target; NaN: no target there.
        double edge_ratio( const vec& a, const vec& b, std::int32_t region ) const
        {
            if ( m_metric != nullptr ) return m_metric->length( a, b );
            if ( m_size == nullptr ) return std::numeric_limits<double>::quiet_NaN();
            const std::array<double, 3> mid{ 0.5 * ( a[ 0 ] + b[ 0 ] ), 0.5 * ( a[ 1 ] + b[ 1 ] ),
                                             0.5 * ( a[ 2 ] + b[ 2 ] ) };
            const double h = evaluate_size( *m_size, mid, region );
            if ( !( h > 0 ) || !std::isfinite( h ) ) return std::numeric_limits<double>::quiet_NaN();
            const double len =
                std::sqrt( ( a[ 0 ] - b[ 0 ] ) * ( a[ 0 ] - b[ 0 ] ) + ( a[ 1 ] - b[ 1 ] ) * ( a[ 1 ] - b[ 1 ] ) +
                           ( a[ 2 ] - b[ 2 ] ) * ( a[ 2 ] - b[ 2 ] ) );
            return len / h;
        }

        /// The corners in the space where the shape is measured.
        std::array<vec, 4> shape_space( const std::array<vec, 4>& c ) const
        {
            std::array<vec, 4> m = c;
            if ( m_metric != nullptr && !m_metric->map( m ) ) return c;
            return m;
        }

        struct tetrahedron
        {
            std::array<vec, 4> space;
            detail::size_shape shape; ///< of `space`
            double size = 0;          ///< longest edge over the longest allowed (0: no target)
        };

        tetrahedron measure( const std::array<vec, 4>& c, std::int32_t region ) const
        {
            tetrahedron t;
            t.space = c;
            if ( m_metric != nullptr )
            {
                if ( !m_metric->map( t.space ) )
                {
                    t.space = c;
                    t.shape = detail::size_shape_of( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
                    return t;
                }
                t.shape = detail::size_shape_of( t.space[ 0 ], t.space[ 1 ], t.space[ 2 ], t.space[ 3 ] );
                t.size = t.shape.longest_edge / m_max_length;
                return t;
            }
            t.shape = detail::size_shape_of( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
            if ( m_size != nullptr )
            {
                const vec centroid = scale( add( add( c[ 0 ], c[ 1 ] ), add( c[ 2 ], c[ 3 ] ) ), 0.25 );
                const double h = evaluate_size( *m_size, centroid, region );
                if ( h > 0 && std::isfinite( h ) ) t.size = t.shape.longest_edge / h;
            }
            return t;
        }

    private:
        const size_field* m_size = nullptr;
        const metric_ref* m_metric = nullptr;
        double m_max_length = 1;
    };
} // namespace tetramesh::refine
