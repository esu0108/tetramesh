#pragma once

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>
#include <tetramesh/validation.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh
{
    struct repair_options
    {
        /// Gaps between open edges (edges of one triangle) up to this wide are closed. 0:
        /// only where the edges coincide exactly. Where the surface intersects itself, points
        /// this close become one. Use a value below the size of the details.
        double tolerance = 0;
        /// As in generate_options: open surfaces, edges of three or more triangles and any
        /// orientation are kept, and faces inside bodies.
        bool plc = false;
        /// Split triangles that intersect along the common lines. Without plc, only the outer
        /// boundary is kept: bodies that overlap or touch become one.
        bool resolve_intersections = true;
        /// Close the holes that remain. Not with plc.
        bool fill_holes = true;
        /// The surface id of the triangles that close holes.
        std::int32_t hole_surface_id = 0;
        /// Connected pieces with a bounding box diagonal below this are removed. 0: none.
        double min_piece_size = 0;
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 0;
    };

    struct repair_counts
    {
        std::size_t merged_vertices = 0;
        std::size_t removed_triangles = 0;      ///< degenerate, duplicate or with invalid coordinates
        std::size_t split_edges = 0;            ///< open edges split at a vertex on them
        std::size_t removed_flaps = 0;          ///< open parts at edges of three or more triangles
        std::size_t removed_pieces = 0;         ///< below min_piece_size
        std::size_t flipped_triangles = 0;      ///< to the orientation of their neighbors
        std::size_t resolved_intersections = 0; ///< pairs of triangles
        std::size_t filled_holes = 0;
        std::size_t open_holes = 0; ///< that could not be filled
    };

    struct repair_result
    {
        surface_mesh surface;
        /// Per vertex and per triangle: that of the input. invalid_index for the vertices on
        /// intersections and the triangles that close holes.
        std::vector<index_t> vertex_sources;
        std::vector<index_t> triangle_sources;
        repair_counts counts;
        /// The problems that are left. If it is valid, generate() accepts the surface, with
        /// the same value of plc.
        validation_report remaining;
    };

    /// Repairs a surface where validate_surface() finds problems. Everything else keeps its
    /// vertices, triangles and surface ids. A body inside another one without contact is a
    /// cavity. The result can still have problems: see repair_result::remaining. Bodies that
    /// meet only at edges or vertices need generate_options::plc.
    /// Errors: invalid_input (malformed arrays, an index out of range, invalid options),
    /// unsupported_geometry (too many elements), out_of_memory.
    [[nodiscard]] result<repair_result> repair_surface( const surface_mesh_view& input,
                                                        const repair_options& options = {} );
} // namespace tetramesh
