#pragma once

#include <tetramesh/index.hpp>

#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace tetramesh
{
    /// The values are stable.
    enum class error_code : std::uint16_t
    {
        invalid_input = 1,             ///< The input violates a documented precondition.
        unsupported_geometry = 2,      ///< Valid input outside the supported scope or capacity.
        numerical_failure = 3,         ///< Coordinates outside the supported numeric range.
        boundary_recovery_failure = 4, ///< A segment or facet of the input could not be recovered.
        /// Reserved. Unmet targets are no errors; see report_unmet().
        refinement_failure = 5,
        out_of_memory = 6,
        cancelled = 7,      ///< Stopped by on_progress.
        internal_error = 8, ///< A bug in tetramesh.
    };

    [[nodiscard]] std::string_view to_string( error_code code ) noexcept;

    /// The stage that detected the error.
    enum class failure_stage : std::uint8_t
    {
        unspecified = 0,
        input_validation = 1,
        delaunay = 2,
        segment_recovery = 3,
        facet_recovery = 4,
        region_classification = 5,
        output_validation = 6,
    };

    [[nodiscard]] std::string_view to_string( failure_stage stage ) noexcept;

    /// `message` is for people, `stage` and `elements` for programs.
    struct error
    {
        error() = default;
        error( error_code c, std::string msg, failure_stage s = failure_stage::unspecified,
               std::vector<index_t> elems = {} )
            : code( c ), message( std::move( msg ) ), stage( s ), elements( std::move( elems ) )
        {
        }

        error_code code{ error_code::internal_error };
        std::string message;
        failure_stage stage{ failure_stage::unspecified };
        /// The offending elements (at most 1000), by stage:
        /// * input_validation: input triangles, or vertices for vertex issues;
        /// * segment_recovery: pairs of input vertices, one per segment;
        /// * facet_recovery: input triangles;
        /// * region_classification: indices into generate_options::region_seeds;
        /// * output_validation: output tetrahedra.
        std::vector<index_t> elements;
    };
} // namespace tetramesh
