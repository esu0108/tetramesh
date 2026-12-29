#pragma once
// Exact point location.

#include "tetramesh/geometry/point.hpp"

#include <cstdint>

namespace tetramesh::geometry
{
    /// `support`: bit i is set iff the barycentric coordinate of vertex i is not zero, so
    /// the set bits are the vertices of the smallest face containing the point. 0
    /// outside.
    struct simplex_location
    {
        bool inside{ false }; ///< inside or on the boundary
        std::uint8_t support{ 0 };

        [[nodiscard]] bool strictly_inside( int vertex_count ) const noexcept
        {
            return inside && support == static_cast<std::uint8_t>( ( 1u << vertex_count ) - 1u );
        }
    };

    [[nodiscard]] simplex_location locate_in_triangle( const point2d& p, const point2d& a, const point2d& b,
                                                       const point2d& c );

    [[nodiscard]] simplex_location locate_in_tetrahedron( const point3d& p, const point3d& a, const point3d& b,
                                                          const point3d& c, const point3d& d );
} // namespace tetramesh::geometry
