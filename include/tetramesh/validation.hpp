#pragma once

#include <tetramesh/error.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace tetramesh
{
    enum class issue_severity : std::uint8_t
    {
        warning,
        error
    };

    /// With the meaning of validation_issue::elements: V vertex, T triangle, S segment.
    enum class issue_kind : std::uint16_t
    {
        empty_mesh = 1,
        non_finite_coordinate,       ///< [V]
        coordinate_out_of_range,     ///< [V] outside the supported range
        index_out_of_range,          ///< [T]
        repeated_vertex_in_triangle, ///< [T]
        degenerate_triangle,         ///< [T] collinear vertices
        duplicate_vertex,            ///< [V, V] equal coordinates
        duplicate_triangle,          ///< [T, T] same vertices
        open_boundary_edge,          ///< [V, V] edge of one triangle
        non_manifold_edge,           ///< [V, V] edge of more than two triangles
        inconsistent_orientation,    ///< [T, T] neighbors with opposite orientation
        non_manifold_vertex,         ///< [V] more than one fan of triangles
        self_intersection,           ///< [T, T]
        unreferenced_vertex,         ///< [V] warning: used by nothing
        invalid_segment,             ///< [S] a vertex out of range, or equal ends
        duplicate_segment,           ///< [S, S] same vertices
        segment_intersection,        ///< [S, T]
        segments_intersect,          ///< [S, S]
        vertex_on_segment,           ///< [V, S]
        vertex_on_triangle,          ///< [V, T]
    };

    [[nodiscard]] std::string_view to_string( issue_kind kind ) noexcept;

    struct validation_issue
    {
        issue_kind kind{};
        issue_severity severity{ issue_severity::error };
        std::array<index_t, 2> elements{ invalid_index, invalid_index };
    };

    /// Checks skipped because of earlier problems.
    enum class validation_check : std::uint8_t
    {
        geometry, ///< degenerate triangles, duplicate vertices
        topology, ///< edges, vertex fans, orientation
        self_intersection,
    };

    struct validation_options
    {
        bool check_self_intersections = true;
        /// Accept open surfaces, edges of three or more triangles and any orientation.
        bool plc = false;
        /// Applies to errors and to warnings separately; the rest is only counted.
        std::size_t max_stored_issues = 1000;
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 0;
    };

    struct validation_report
    {
        std::vector<validation_issue> issues;
        std::size_t error_count = 0;
        std::size_t warning_count = 0;
        bool truncated = false; ///< not all issues are stored
        std::vector<validation_check> skipped_checks;

        std::size_t vertex_count = 0;
        std::size_t triangle_count = 0;
        /// Connected by shared vertices.
        std::size_t component_count = 0;

        [[nodiscard]] bool is_valid() const noexcept { return error_count == 0 && skipped_checks.empty(); }
        [[nodiscard]] std::size_t count( issue_kind kind ) const noexcept;
    };

    /// Checks a surface; nothing is changed or repaired. Problems of the surface are in
    /// the report; an error means malformed arrays or out_of_memory.
    [[nodiscard]] result<validation_report> validate_surface( const surface_mesh_view& mesh,
                                                              const validation_options& options = {} );

    /// The first error of a report that is not valid.
    [[nodiscard]] error to_error( const validation_report& report );
} // namespace tetramesh
