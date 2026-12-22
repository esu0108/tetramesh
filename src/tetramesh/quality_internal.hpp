#pragma once
// Parts of evaluate_tetrahedron() for hot loops, with identical values.

#include <array>

namespace tetramesh::detail
{
    struct size_shape
    {
        double radius_edge_ratio;
        double longest_edge;
    };

    [[nodiscard]] size_shape size_shape_of( const std::array<double, 3>& a, const std::array<double, 3>& b,
                                            const std::array<double, 3>& c, const std::array<double, 3>& d );

    [[nodiscard]] double min_dihedral_of( const std::array<double, 3>& a, const std::array<double, 3>& b,
                                          const std::array<double, 3>& c, const std::array<double, 3>& d );
} // namespace tetramesh::detail
