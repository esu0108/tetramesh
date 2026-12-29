#pragma once
// The public output from the internal triangulation.

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/improvement.hpp"
#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/refine/refiner.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

namespace tetramesh::detail
{
    /// The mesh with its boundary triangles and segment edges, and the statistics that repeat its
    /// sizes. surface: what the mesh was made from.
    /// interior_faces: also list the constraint faces inside a region, from both sides.
    [[nodiscard]] result<generate_result> build_tet_mesh( const editing::constrained_mesh& mesh, meshed_surface surface,
                                                          bool interior_faces = false );

    /// Moves the feature sizes out of `from`.
    void store_refinement_results( refinement_statistics& to, mesh_diagnostics& diagnostics,
                                   refine::refine_statistics& from );

    void store_optimization_results( generate_statistics& to, const improvement& improved );

    /// internal_error if validate_mesh() finds an issue, or if an input triangle is
    /// missing and that is not allowed. `who` starts the message.
    [[nodiscard]] result<void> check_output( const tet_mesh& out, const surface_mesh_view& input, unsigned threads,
                                             bool allow_uncovered, const char* who );

    /// The statistics shared by generate() and the functions of adapt.hpp.
    template <typename Statistics>
    void take_statistics( Statistics& to, const generate_statistics& from )
    {
        to.steiner_points = from.steiner_points;
        to.tetrahedra = from.tetrahedra;
        to.regions = from.regions;
        to.optimization = from.optimization;
        to.rounding = from.rounding;
    }
} // namespace tetramesh::detail
