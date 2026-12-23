#pragma once

#include "tetramesh/geometry/vec3.hpp"

namespace tetramesh::editing
{
    using vec = geometry::point3d;
    using geometry::add;
    using geometry::cross;
    using geometry::dot;
    using geometry::length;
    using geometry::scale;
    using geometry::sub;
    using geometry::tetrahedron_circumcenter;
    using geometry::triangle_circumcenter;
} // namespace tetramesh::editing
