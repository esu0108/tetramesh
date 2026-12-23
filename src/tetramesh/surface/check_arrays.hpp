#pragma once

#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <string>

namespace tetramesh::surface
{
    /// The sizes of the arrays of a surface. The messages start with `who`. Errors:
    /// invalid_input, unsupported_geometry (too many elements).
    [[nodiscard]] result<void> check_sizes( const surface_mesh_view& surface, const std::string& who );

    /// Also the vertex indices.
    [[nodiscard]] result<void> check_arrays( const surface_mesh_view& surface, const std::string& who );
} // namespace tetramesh::surface
