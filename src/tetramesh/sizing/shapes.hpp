#pragma once
// The parts of space that a size field gives a size to. Each has the same members:
//   distance( p, limit )     the distance to p, 0 inside; may be anything from `limit` on
//                            if it is not below it
//   meets( corners, around ) whether it touches the tetrahedron with this bounding box
//   volume_within( margin )  roughly the volume of the points up to `margin` from it

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <vector>

namespace tetramesh::sizing
{
    class ball
    {
    public:
        ball( const geometry::point3d& center, double radius ) : m_center( center ), m_radius( radius ) {}

        [[nodiscard]] double distance( const geometry::point3d& p, double limit ) const;
        [[nodiscard]] bool meets( const geometry::tetrahedron_corners& t, const geometry::bounding_box& around ) const;
        [[nodiscard]] double volume_within( double margin ) const;

    private:
        geometry::point3d m_center;
        double m_radius;
    };

    class box
    {
    public:
        explicit box( const geometry::bounding_box& bounds ) : m_bounds( bounds ) {}

        [[nodiscard]] double distance( const geometry::point3d& p, double limit ) const;
        [[nodiscard]] bool meets( const geometry::tetrahedron_corners& t, const geometry::bounding_box& around ) const;
        [[nodiscard]] double volume_within( double margin ) const;

    private:
        geometry::bounding_box m_bounds;
    };

    /// Everything up to `reach` from the triangles. A segment is a triangle whose last two
    /// corners are equal.
    class triangle_layer
    {
    public:
        triangle_layer( std::vector<geometry::triangle_corners> triangles, double reach );

        [[nodiscard]] double distance( const geometry::point3d& p, double limit ) const;
        [[nodiscard]] bool meets( const geometry::tetrahedron_corners& t, const geometry::bounding_box& around ) const;
        [[nodiscard]] double volume_within( double margin ) const;

    private:
        std::vector<geometry::triangle_corners> m_triangles;
        double m_reach;
        spatial::box_tree m_tree;
    };
} // namespace tetramesh::sizing
