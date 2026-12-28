#pragma once
// Narrow triangles in smooth parts of the input surface. New points on two of their long
// edges are as close as the triangle is narrow, and the mesh around them would become as
// fine as that.

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/refine/input_triangles.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    struct edge_radius
    {
        std::uint64_t edge;
        double radius;
    };

    /// The radii of the regions to protect around their long edges. An edge of two such
    /// triangles is listed twice. size: nullptr if there is none.
    [[nodiscard]] std::vector<edge_radius> narrow_triangle_radii( const input_triangles& input,
                                                                  const constrained_mesh& mesh,
                                                                  const sizing::size_evaluator* size,
                                                                  unsigned threads );
} // namespace tetramesh::refine
