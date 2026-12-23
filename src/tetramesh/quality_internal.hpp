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

    /// The smallest dihedral angle of many tetrahedra, in degrees; 180 if there are none.
    class smallest_dihedral
    {
    public:
        /// The corners. Without a positive volume, the angle is 0.
        void include( const std::array<std::array<double, 3>, 4>& p );
        [[nodiscard]] double degrees() const noexcept { return m_degrees; }

    private:
        double m_degrees = 180;
        // The direction of the angle.
        double m_cos = -1;
        double m_sin = 0;
    };
} // namespace tetramesh::detail
