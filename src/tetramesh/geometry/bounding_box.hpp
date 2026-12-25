#pragma once

#include "tetramesh/geometry/point.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace tetramesh::geometry
{
    /// Empty (lo > hi) until a point is included.
    struct bounding_box
    {
        static constexpr double inf = std::numeric_limits<double>::infinity();

        point3d lo{ inf, inf, inf };
        point3d hi{ -inf, -inf, -inf };

        /// Contains every point.
        [[nodiscard]] static bounding_box unbounded() noexcept { return { { -inf, -inf, -inf }, { inf, inf, inf } }; }

        void include( const point3d& p ) noexcept
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                lo[ k ] = std::min( lo[ k ], p[ k ] );
                hi[ k ] = std::max( hi[ k ], p[ k ] );
            }
        }
        void include( const bounding_box& b ) noexcept
        {
            include( b.lo );
            include( b.hi );
        }
        [[nodiscard]] bool contains( const point3d& p ) const noexcept
        {
            for ( std::size_t k = 0; k < 3; ++k )
                if ( p[ k ] < lo[ k ] || p[ k ] > hi[ k ] ) return false;
            return true;
        }
        /// Touching boxes overlap.
        [[nodiscard]] bool overlaps( const bounding_box& b ) const noexcept
        {
            for ( std::size_t k = 0; k < 3; ++k )
                if ( b.lo[ k ] > hi[ k ] || lo[ k ] > b.hi[ k ] ) return false;
            return true;
        }
        /// By the distance on each side.
        [[nodiscard]] bounding_box widened( double by ) const noexcept
        {
            bounding_box out = *this;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                out.lo[ k ] -= by;
                out.hi[ k ] += by;
            }
            return out;
        }
        /// The longest side.
        [[nodiscard]] double extent() const noexcept
        {
            return std::max( { hi[ 0 ] - lo[ 0 ], hi[ 1 ] - lo[ 1 ], hi[ 2 ] - lo[ 2 ] } );
        }
    };
} // namespace tetramesh::geometry
