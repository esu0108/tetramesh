#pragma once

#include "tetramesh/geometry/location.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <vector>

namespace tetramesh::spatial
{
    /// Finds the positively oriented tetrahedra of a mesh by position.
    class tet_tree
    {
    public:
        struct hit
        {
            index_t tetrahedron{ invalid_index };
            geometry::simplex_location location;
        };

        /// No coordinate may be above the supported range. Those below it, also of the points
        /// to find, are taken as 0.
        tet_tree( std::vector<double> coordinates, std::vector<index_t> tetrahedra );

        /// The tetrahedron with the lowest index that contains p. Exact.
        [[nodiscard]] hit find( const geometry::point3d& p ) const;

        [[nodiscard]] std::array<geometry::point3d, 4> corners( index_t t ) const;

    private:
        std::vector<double> m_coordinates;
        std::vector<index_t> m_tetrahedra;
        box_tree m_tree;
    };
} // namespace tetramesh::spatial
