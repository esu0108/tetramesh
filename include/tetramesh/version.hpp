#pragma once

#include <tetramesh/version_config.hpp>

#include <string_view>

namespace tetramesh
{
    struct version_info
    {
        int major;
        int minor;
        int patch;
    };

    /// Version of the compiled library; TETRAMESH_VERSION_* is that of the headers.
    [[nodiscard]] version_info version() noexcept;

    [[nodiscard]] std::string_view version_string() noexcept;
} // namespace tetramesh
