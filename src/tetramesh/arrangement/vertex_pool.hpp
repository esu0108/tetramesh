#pragma once

#include "tetramesh/geometry/point.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace tetramesh::arrangement
{
    /// Adds points to a list, but only where there is none within a distance.
    class vertex_pool
    {
    public:
        /// Starts with these of the points.
        vertex_pool( std::vector<geometry::point3d>& points, const std::vector<index_t>& known, double distance );

        /// The nearest known point within the distance, or else a new one.
        index_t add( const geometry::point3d& p );

        [[nodiscard]] double distance() const noexcept { return m_distance; }

    private:
        [[nodiscard]] std::uint64_t cell( const geometry::point3d& p, int dx, int dy, int dz ) const;

        std::vector<geometry::point3d>& m_points;
        double m_distance;
        std::unordered_map<std::uint64_t, std::vector<index_t>> m_cells;
    };
} // namespace tetramesh::arrangement
