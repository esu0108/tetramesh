#pragma once

#include "tetramesh/refine/refinement_state.hpp"

#include <cstddef>

namespace tetramesh::refine
{
    /// The default bound of the points added: a fixed part, and with a size field a
    /// multiple of the integral of 1 / h^3, which is estimated by sampling.
    [[nodiscard]] std::size_t default_point_budget( const refinement_state& state );
} // namespace tetramesh::refine
