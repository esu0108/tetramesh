#pragma once

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstddef>
#include <vector>

namespace tetramesh
{
    struct improve_surface_options
    {
        /// Triangles with a smaller angle are improved. At most 60.
        double min_angle_deg = 25;
        /// Edges where the normals of the two triangles differ by more are sharp, and kept.
        double sharp_angle_deg = 40;
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 0;
    };

    struct improve_surface_result
    {
        surface_mesh surface;
        /// Per vertex: that of the input. Per triangle: one of the input that was nearby, with the
        /// same surface id.
        std::vector<index_t> vertex_sources;
        std::vector<index_t> triangle_sources;
        /// A bound for the distance between the two surfaces, not above the tolerance.
        double deviation = 0;
        /// Triangles that still have an angle below min_angle_deg.
        std::size_t thin_triangles = 0;
    };

    /// Removes thin triangles, which lead to flat tetrahedra: it exchanges edges and removes
    /// vertices. No vertex moves. Every point of each of the two surfaces is within `tolerance`
    /// (positive) of the other one. The surface does not intersect itself afterwards. Sharp
    /// edges, edges between surface ids, segments, open edges and edges of three or more
    /// triangles stay as they are. Edges of triangles narrower than the tolerance do not count
    /// as sharp.
    /// Errors: invalid_input (invalid options, or a surface that generate() rejects even with
    /// plc), numerical_failure (coordinates out of range), unsupported_geometry (too many
    /// elements), out_of_memory.
    [[nodiscard]] result<improve_surface_result> improve_surface( const surface_mesh_view& input, double tolerance,
                                                                  const improve_surface_options& options = {} );
} // namespace tetramesh
