#pragma once

#include <tetramesh/error.hpp>

#include <expected>

namespace tetramesh
{
    /// A value or an error.
    template <class T>
    using result = std::expected<T, error>;
} // namespace tetramesh
