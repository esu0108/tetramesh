#pragma once

#include <algorithm>
#include <cmath>

namespace tetramesh::refine
{
    /// How short the refinement may make an edge: the larger of a global bound and a local
    /// one. Both are limited by the size asked for.
    class edge_floor
    {
    public:
        /// The global bound over the shortest input edge, or over the size if that is
        /// smaller.
        static constexpr double global_ratio = 1.0 / 32;
        /// The local bound is at most this times the size.
        static constexpr double size_ratio = 0.25;

        /// No bound.
        edge_floor() = default;

        /// global: the global bound of the mesh; local_factor: the local bound over the
        /// feature size (0: none); size: infinity for none.
        edge_floor( double global, double local_factor, double size )
            : m_global( std::min( global, global_ratio * size ) ), m_local_factor( local_factor ),
              m_local_cap( size_ratio * size )
        {
        }

        /// The bound where the feature size is this.
        [[nodiscard]] double at( double feature_size ) const
        {
            if ( !( m_local_factor > 0 ) ) return m_global;
            const double local = std::min( m_local_factor * feature_size, m_local_cap );
            return std::isfinite( local ) ? std::max( m_global, local ) : m_global;
        }

        /// With the local bound scaled.
        [[nodiscard]] edge_floor with_local_scaled( double ratio ) const
        {
            edge_floor f = *this;
            f.m_local_factor *= ratio;
            f.m_local_cap *= ratio;
            return f;
        }

    private:
        double m_global = 0;
        double m_local_factor = 0;
        double m_local_cap = 0;
    };
} // namespace tetramesh::refine
