#pragma once
// Sorting networks for 3 and 4 elements.

#include <array>
#include <utility>

namespace tetramesh::support
{
    template <class T>
    inline void compare_swap( T& a, T& b ) noexcept
    {
        if ( b < a ) std::swap( a, b );
    }

    template <class T>
    [[nodiscard]] inline std::array<T, 3> sorted( std::array<T, 3> v ) noexcept
    {
        compare_swap( v[ 0 ], v[ 1 ] );
        compare_swap( v[ 1 ], v[ 2 ] );
        compare_swap( v[ 0 ], v[ 1 ] );
        return v;
    }

    template <class T>
    [[nodiscard]] inline std::array<T, 4> sorted( std::array<T, 4> v ) noexcept
    {
        compare_swap( v[ 0 ], v[ 1 ] );
        compare_swap( v[ 2 ], v[ 3 ] );
        compare_swap( v[ 0 ], v[ 2 ] );
        compare_swap( v[ 1 ], v[ 3 ] );
        compare_swap( v[ 1 ], v[ 2 ] );
        return v;
    }
} // namespace tetramesh::support
