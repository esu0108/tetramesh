#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>
#include <tetramesh/validation.hpp>

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh
{
    /// The inside of a closed surface.
    struct body
    {
        /// As generate() accepts it without plc. Surfaces nested in others are cavities.
        surface_mesh_view surface;
        /// No value: the body is cut out of those before it.
        std::optional<std::int32_t> region_id;
    };

    struct combine_options
    {
        /// Bodies this close to each other touch: the gap or the overlap between them is closed.
        /// The rounding of double is always allowed for. Use a few times the rounding for float
        /// coordinates, as in binary STL files. Much larger values can fail.
        double gap = 0;
        /// Moves points of the surface by up to this much to remove the short edges where
        /// surfaces cut each other close to a vertex. This avoids tetrahedra of a poor shape. On
        /// curved surfaces, 1/10 to 1/4 of the edges of the surface is a good start.
        double tolerance = 0;
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 0;
    };

    struct combine_result
    {
        /// For generate(), with generate_options::plc. Without segments.
        surface_mesh surface;
        /// For generate_options::region_seeds. A space can have several.
        std::vector<region_seed> region_seeds;
        /// Per triangle: the body it comes from, and the triangle of that body.
        std::vector<index_t> triangle_bodies;
        std::vector<index_t> triangle_sources;
        /// The problems of the surface. If it is valid, generate() accepts the surface.
        validation_report remaining;
    };

    /// Combines bodies that may overlap, touch or contain each other to one surface that
    /// separates their regions. Where bodies overlap, the last one counts. There is no surface
    /// between bodies with the same region id.
    /// Errors: invalid_input (no bodies, or a surface that generate() rejects),
    /// numerical_failure (coordinates out of range, or a space too thin to find a point in
    /// it), unsupported_geometry (segments, or too many elements), out_of_memory.
    [[nodiscard]] result<combine_result> combine_bodies( std::span<const body> bodies,
                                                         const combine_options& options = {} );
} // namespace tetramesh
