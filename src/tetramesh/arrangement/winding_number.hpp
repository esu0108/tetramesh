#pragma once

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::arrangement
{
    /// How often triangles wind around a point. Far groups of them count as one (Barill et
    /// al. 2018), so round the result to a whole or half number.
    class winding_number
    {
    public:
        /// weights: how often each triangle counts.
        winding_number( std::span<const geometry::point3d> points, std::span<const support::triple> triangles,
                        std::span<const int> weights );

        /// Not for points on the triangles.
        [[nodiscard]] double at( const geometry::point3d& p ) const { return without( p, invalid_index ); }

        /// The normal points from behind to ahead.
        struct both_sides
        {
            double behind;
            double ahead;
        };
        /// At the center of a triangle.
        [[nodiscard]] both_sides beside( std::size_t t ) const;

    private:
        struct node
        {
            geometry::point3d center{ 0, 0, 0 }; // by area
            geometry::point3d normal{ 0, 0, 0 }; // the sum, times the area
            double radius = 0;
            std::size_t first = 0; // in m_order
            std::size_t last = 0;
            std::size_t right = 0; // the other child is the next node; 0: leaf
        };

        [[nodiscard]] double without( const geometry::point3d& p, std::size_t skipped ) const;
        void build( std::size_t first, std::size_t last );
        [[nodiscard]] double of_triangle( const geometry::point3d& p, index_t t ) const;

        std::span<const geometry::point3d> m_points;
        std::span<const support::triple> m_triangles;
        std::span<const int> m_weights;
        std::vector<geometry::point3d> m_centers;
        std::vector<index_t> m_order;
        std::vector<node> m_nodes;
    };
} // namespace tetramesh::arrangement
