#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/size_field.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh
{
    /// Checks the values of a size field, without calling its function. Errors:
    /// invalid_input (sizes not positive and finite, and so on).
    [[nodiscard]] result<void> check_size_field( const size_field& field );

    /// The size at p; infinity if there is none. Without the gradation around regions,
    /// which needs the mesh.
    [[nodiscard]] double evaluate_size( const size_field& field, const std::array<double, 3>& p,
                                        std::int32_t region_id );

    /// The triangles of the input with this surface id: `size` within `distance` of them.
    /// With distance 0, for the tetrahedra that touch them.
    /// Errors: invalid_input (no such triangle, an index out of range).
    [[nodiscard]] result<size_field::patch> surface_patch( const surface_mesh_view& input, std::int32_t surface_id,
                                                           double size, double distance = 0 );

    /// The same for constraint segments of the input, by their indices.
    [[nodiscard]] result<size_field::patch> segment_patch( const surface_mesh_view& input,
                                                           std::span<const index_t> segments, double size,
                                                           double distance = 0 );

    struct size_report
    {
        std::size_t tetrahedra = 0;
        std::size_t oversized = 0;
        /// Largest longest edge / size.
        double max_ratio = 0;
        double mean_ratio = 0;
        std::vector<index_t> violating; ///< the first 1000
    };

    /// Compares the longest edge of each tetrahedron with the size at its centroid and with
    /// those of the balls, boxes and patches that it meets.
    [[nodiscard]] size_report analyze_size( const tet_mesh& mesh, const size_field& field );
} // namespace tetramesh
