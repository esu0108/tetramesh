#pragma once

#include "tetramesh/refine/refinement_state.hpp"

#include <cstddef>

namespace tetramesh::refine
{
    struct point_forecast
    {
        double expected;   ///< usual number of points that the refinement adds
        std::size_t limit; ///< the default bound
    };

    /// From the number of input points, and with a size field from the integral of 1 / h^3,
    /// which is estimated by sampling.
    [[nodiscard]] point_forecast forecast_points( const refinement_state& state );
} // namespace tetramesh::refine
