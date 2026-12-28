#pragma once
// The shape of a tetrahedron in rounded coordinates.

#include "tetramesh/geometry/point.hpp"

#include <array>

namespace tetramesh::geometry
{
    /// The edges from corner a, and what follows from them.
    struct tetrahedron_edges
    {
        point3d ab, ac, ad;
        point3d ac_x_ad;
        double volume;
        double shortest;
        double longest;
    };

    [[nodiscard]] tetrahedron_edges edges_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d );

    [[nodiscard]] double circumradius_of( const tetrahedron_edges& e );

    /// y and x of the dihedral angle at each edge.
    [[nodiscard]] std::array<std::array<double, 2>, 6> dihedral_directions( const std::array<point3d, 4>& corners );

    struct size_shape
    {
        double radius_edge_ratio; ///< infinite without a positive volume
        double longest_edge;
    };

    [[nodiscard]] size_shape size_shape_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d );

    [[nodiscard]] double min_dihedral_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d );

    /// The smallest dihedral angle of many tetrahedra, in degrees; 180 if there are none.
    class smallest_dihedral
    {
    public:
        /// Without a positive volume, the angle is 0.
        void include( const std::array<point3d, 4>& corners );
        [[nodiscard]] double degrees() const noexcept { return m_degrees; }

    private:
        double m_degrees = 180;
        // The direction of the angle.
        double m_cos = -1;
        double m_sin = 0;
    };
} // namespace tetramesh::geometry
