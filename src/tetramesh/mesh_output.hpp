#pragma once
// The public output from the internal triangulation.

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/refine/refiner.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

namespace tetramesh::detail
{
    /// The mesh with its boundary triangles and segment edges. surface: what the mesh was made
    /// from. Also stores the statistics that repeat the sizes of the mesh.
    [[nodiscard]] result<tet_mesh> build_tet_mesh( const editing::constrained_mesh& mesh, meshed_surface surface,
                                                   generate_statistics& statistics );

    /// Moves the feature sizes out of `from`.
    void store_refinement_results( refinement_statistics& to, mesh_diagnostics& diagnostics,
                                   refine::refine_statistics& from );

    /// internal_error if validate_mesh() finds an issue, or if an input triangle is
    /// missing and that is not allowed. `who` starts the message.
    [[nodiscard]] result<void> check_output( const tet_mesh& out, const surface_mesh_view& input, unsigned threads,
                                             bool allow_uncovered, const char* who );
} // namespace tetramesh::detail
