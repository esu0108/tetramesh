#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <type_traits>

namespace tetramesh::io
{
    /// The value stored at p in the given byte order.
    template <class T>
        requires std::is_arithmetic_v<T>
    [[nodiscard]] T load( const char* p, std::endian order )
    {
        std::array<char, sizeof( T )> bytes;
        std::copy_n( p, sizeof( T ), bytes.begin() );
        if ( order != std::endian::native ) std::ranges::reverse( bytes );
        return std::bit_cast<T>( bytes );
    }
} // namespace tetramesh::io
