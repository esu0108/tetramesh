#pragma once
// Narrow triangles in smooth parts of the input surface. New points on two of their long
// edges are as close as the triangle is narrow, and the mesh around them would become as
// fine as that.

#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/input_triangles.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <cstdint>
#include <map>

namespace tetramesh::refine
{
    /// The radii of the regions to protect around their long edges. size: nullptr if there
    /// is none.
    [[nodiscard]] std::map<std::uint64_t, double>
    narrow_triangle_radii( const input_triangles& input, const working_mesh& mesh, const sizing::size_evaluator* size );
} // namespace tetramesh::refine
