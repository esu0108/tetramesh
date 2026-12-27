#pragma once
// Keys of edges and faces.

#include "tetramesh/support/small_sort.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>

namespace tetramesh::support
{
    using triple = std::array<index_t, 3>;

    [[nodiscard]] constexpr std::uint64_t directed_edge_key( index_t a, index_t b ) noexcept
    {
        return ( std::uint64_t{ a } << 32 ) | b;
    }

    /// The same for ab and ba; the smaller vertex is the upper half.
    [[nodiscard]] constexpr std::uint64_t edge_key( index_t a, index_t b ) noexcept
    {
        return a < b ? directed_edge_key( a, b ) : directed_edge_key( b, a );
    }

    /// Not the key of any edge.
    inline constexpr std::uint64_t no_edge = ~std::uint64_t{ 0 };

    /// The vertices, in the order of the key.
    [[nodiscard]] constexpr std::array<index_t, 2> edge_vertices( std::uint64_t key ) noexcept
    {
        return { static_cast<index_t>( key >> 32 ), static_cast<index_t>( key & 0xffffffffu ) };
    }

    /// Equal iff the faces have the same vertices. No template, so that it takes a braced
    /// list.
    [[nodiscard]] inline triple sorted( triple f ) noexcept
    {
        return sorted<index_t>( f );
    }

    /// The face seen from its other side.
    [[nodiscard]] constexpr triple reversed( const triple& f ) noexcept
    {
        return { f[ 0 ], f[ 2 ], f[ 1 ] };
    }

    /// The smallest vertex first: equal iff the faces have the same vertices and
    /// orientation.
    [[nodiscard]] constexpr triple oriented_key( const triple& f ) noexcept
    {
        if ( f[ 1 ] < f[ 0 ] && f[ 1 ] < f[ 2 ] ) return { f[ 1 ], f[ 2 ], f[ 0 ] };
        if ( f[ 2 ] < f[ 0 ] && f[ 2 ] < f[ 1 ] ) return { f[ 2 ], f[ 0 ], f[ 1 ] };
        return f;
    }

    struct triple_hash
    {
        std::size_t operator()( const triple& f ) const noexcept
        {
            std::uint64_t h = f[ 0 ];
            h = h * 0x9E3779B97F4A7C15ull ^ f[ 1 ];
            h = h * 0x9E3779B97F4A7C15ull ^ f[ 2 ];
            return static_cast<std::size_t>( h ^ ( h >> 29 ) );
        }
    };

    /// v.size() if x is none of them.
    template <std::size_t N>
    [[nodiscard]] constexpr std::size_t place_of( const std::array<index_t, N>& v, index_t x ) noexcept
    {
        std::size_t i = 0;
        while ( i < N && v[ i ] != x ) ++i;
        return i;
    }

    /// The vertex other than a, b and c; invalid_index if there is none.
    [[nodiscard]] constexpr index_t other_vertex( const std::array<index_t, 4>& v, index_t a, index_t b,
                                                  index_t c ) noexcept
    {
        for ( const index_t x : v )
            if ( x != a && x != b && x != c ) return x;
        return invalid_index;
    }

    /// Face i of the positively oriented tetrahedron v, with the tetrahedron on its
    /// positive side.
    template <class Vertices>
    [[nodiscard]] constexpr triple inward_face( const Vertices& v, std::size_t i ) noexcept
    {
        switch ( i )
        {
        case 0:
            return { v[ 1 ], v[ 3 ], v[ 2 ] };
        case 1:
            return { v[ 0 ], v[ 2 ], v[ 3 ] };
        case 2:
            return { v[ 0 ], v[ 3 ], v[ 1 ] };
        default:
            return { v[ 0 ], v[ 1 ], v[ 2 ] };
        }
    }
} // namespace tetramesh::support
