#pragma once
// The connected spaces between the constraint faces, and which of them are meshed: by
// their nesting or by the seeds.

#include <tetramesh/generate.hpp>

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/constraints.hpp"

#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace tetramesh::detail
{
    constexpr std::uint32_t outside_component = 0;
    constexpr std::uint32_t no_component = std::numeric_limits<std::uint32_t>::max();

    struct space_classification
    {
        std::vector<std::uint32_t> component; ///< per tetrahedron slot; 0 is the outside
        std::uint32_t count = 0;              ///< with the outside
        std::vector<std::int32_t> region;     ///< per space
        std::vector<char> meshed;             ///< per space
        /// The constraint faces between two spaces that are not meshed. None without seeds.
        std::vector<support::triple> left_out;
    };

    /// Errors: unsupported_geometry (nesting depth of 3 or more without seeds),
    /// invalid_input (bad seeds; an input triangle that borders no meshed space),
    /// internal_error.
    [[nodiscard]] result<space_classification> classify_spaces( const delaunay::triangulation& tr,
                                                                const editing::face_map& constraint_faces,
                                                                std::span<const region_seed> seeds, bool plc,
                                                                unsigned threads );
} // namespace tetramesh::detail
