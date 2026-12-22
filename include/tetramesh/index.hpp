#pragma once

#include <cstdint>
#include <limits>
#include <optional>
#include <type_traits>

namespace tetramesh
{
    /// Index of a vertex, triangle, tetrahedron and so on.
    using index_t = std::uint32_t;

    /// "No element".
    inline constexpr index_t invalid_index = ( std::numeric_limits<index_t>::max )(); // not the macro of <windows.h>

    inline constexpr std::uint64_t max_element_count = static_cast<std::uint64_t>( invalid_index );

    /// The size as an index; nullopt if it is not a valid one.
    template <class Integer>
    [[nodiscard]] constexpr std::optional<index_t> checked_index( Integer value ) noexcept
    {
        static_assert( std::is_integral_v<Integer> );
        if constexpr ( std::is_signed_v<Integer> )
        {
            if ( value < 0 )
            {
                return std::nullopt;
            }
        }
        if ( static_cast<std::uint64_t>( value ) >= max_element_count )
        {
            return std::nullopt;
        }
        return static_cast<index_t>( value );
    }
} // namespace tetramesh
