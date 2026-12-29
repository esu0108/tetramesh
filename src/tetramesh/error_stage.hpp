#pragma once

#include <tetramesh/error.hpp>
#include <tetramesh/result.hpp>

#include <utility>

namespace tetramesh::detail
{
    /// The error, with this stage if it has none.
    [[nodiscard]] inline std::unexpected<error> with_stage( error e, failure_stage stage )
    {
        if ( e.stage == failure_stage::unspecified ) e.stage = stage;
        return std::unexpected( std::move( e ) );
    }
} // namespace tetramesh::detail
