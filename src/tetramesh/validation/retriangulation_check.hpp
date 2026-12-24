#pragma once
// Checks tet_mesh::surface_triangles, the triangles of the input after the coplanar ones were
// joined and divided again.

#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <optional>

namespace tetramesh::validation
{
    struct retriangulation_issue
    {
        index_t element = invalid_index; ///< a triangle, or a group if its outline is wrong
        const char* message = nullptr;
    };

    /// The groups of the mesh must be the coplanar ones of the input. In each group, the triangles
    /// of both must have the same plane, vertices, orientation and outline. points: those of the
    /// input. The arrays must have the right sizes, and the indices of the input must be valid.
    [[nodiscard]] std::optional<retriangulation_issue> check_retriangulation( const tet_mesh& mesh,
                                                                              const surface_mesh_view& input,
                                                                              const geometry::point_store& points,
                                                                              unsigned threads );
} // namespace tetramesh::validation
