#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::geometry
{
    struct point2d
    {
        double x;
        double y;

        [[nodiscard]] friend bool operator==( const point2d&, const point2d& ) = default;
    };

    /// A point or a vector.
    using point3d = std::array<double, 3>;

    [[nodiscard]] inline bool is_finite( const point3d& p ) noexcept
    {
        return std::isfinite( p[ 0 ] ) && std::isfinite( p[ 1 ] ) && std::isfinite( p[ 2 ] );
    }

    /// Point v of the array x y z x y z ...
    [[nodiscard]] inline point3d point_at( std::span<const double> coordinates, std::size_t v )
    {
        return { coordinates[ 3 * v ], coordinates[ 3 * v + 1 ], coordinates[ 3 * v + 2 ] };
    }

    [[nodiscard]] inline std::vector<point3d> to_points( std::span<const double> coordinates )
    {
        std::vector<point3d> points( coordinates.size() / 3 );
        for ( std::size_t i = 0; i < points.size(); ++i ) points[ i ] = point_at( coordinates, i );
        return points;
    }
} // namespace tetramesh::geometry
