#pragma once

#include <cstdint>
#include <functional>
#include <string_view>

namespace tetramesh
{
    enum class progress_stage : std::uint8_t
    {
        input_validation,
        tetrahedralization,
        boundary_recovery,
        refinement,
        coarsening,
        anisotropic_adaptation,
        optimization,
        output, ///< writing and checking the result
    };

    [[nodiscard]] std::string_view to_string( progress_stage stage ) noexcept;

    struct progress
    {
        progress_stage stage;
        /// Estimated part of the whole call that is done, from 0 to 1. It never decreases, but
        /// its speed can change a lot.
        double fraction;
    };

    /// Return false to stop: the function then returns error_code::cancelled. Called at the
    /// start of each stage and up to about 20 times a second, always from the thread that
    /// called the function.
    using progress_callback = std::function<bool( const progress& )>;
} // namespace tetramesh
