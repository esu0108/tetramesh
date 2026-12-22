#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/size_field.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh
{
    /// Errors: invalid_input (sizes not positive and finite, and so on). Does not call
    /// the function.
    [[nodiscard]] result<void> check_size_field( const size_field& field );

    /// The size at p; infinity if there is none.
    [[nodiscard]] double evaluate_size( const size_field& field, const std::array<double, 3>& p,
                                        std::int32_t region_id );

    struct size_report
    {
        std::size_t tetrahedra = 0;
        std::size_t oversized = 0;
        /// Largest longest edge / size.
        double max_ratio = 0;
        double mean_ratio = 0;
        std::vector<index_t> violating; ///< the first 1000
    };

    /// Compares the longest edge of each tetrahedron with the size at its centroid.
    [[nodiscard]] size_report analyze_size( const tet_mesh& mesh, const size_field& field );
} // namespace tetramesh
