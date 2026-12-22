#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace tetramesh
{
    enum class mesh_issue_kind : std::uint8_t
    {
        malformed_arrays,      ///< inconsistent sizes, or input vertices changed
        invalid_steiner_point, ///< coordinates that are not the rounding of the record
        invalid_tetrahedron,   ///< a vertex out of range or repeated
        non_positive_tetrahedron,
        non_conforming_face, ///< a face of more than two tetrahedra, or twice on one side
        wrong_neighbor,
        wrong_boundary_triangle,
        facet_not_covered,       ///< an input triangle is not exactly covered by its boundary triangles
        surface_retriangulation, ///< surface_triangles does not match the coplanar groups of the input
        segment_not_covered,     ///< an input segment is not a chain of mesh edges
    };

    struct mesh_issue
    {
        mesh_issue_kind kind;
        index_t element = invalid_index; ///< a tetrahedron, boundary triangle or input triangle
        std::string detail;
    };

    struct mesh_validation_report
    {
        std::vector<mesh_issue> issues; ///< at most 100
        std::size_t issue_count = 0;
        /// Input triangles without boundary triangles; possible only with region seeds.
        std::size_t uncovered_facets = 0;
        /// Input segments without edges; possible only with region seeds.
        std::size_t uncovered_segments = 0;
        [[nodiscard]] bool is_valid() const noexcept { return issue_count == 0; }
    };

    /// Checks a generated mesh against its input, exactly: valid and positively oriented
    /// tetrahedra, conforming faces, correct neighbors, and boundary triangles and
    /// segment edges that cover the input. generate() does this for every result.
    /// It does not detect overlaps between parts of a mesh that share no face.
    [[nodiscard]] mesh_validation_report validate_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                                        unsigned threads = 0 );
} // namespace tetramesh
