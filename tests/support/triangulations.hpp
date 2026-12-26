#pragma once
// For tests of the triangulation and its cavities.

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <random>
#include <vector>

namespace tetramesh::test
{
    /// For find_cavity() without constraint faces.
    inline constexpr auto no_constraint = []( const std::array<index_t, 3>& )
    {
        return false;
    };

    /// In the unit cube.
    inline std::vector<std::array<double, 3>> random_points( std::size_t n, unsigned seed )
    {
        std::mt19937_64 rng( seed );
        const auto coordinate = [ & ]
        {
            return static_cast<double>( rng() >> 11 ) * 0x1p-53;
        };
        std::vector<std::array<double, 3>> p( n );
        for ( auto& q : p ) q = { coordinate(), coordinate(), coordinate() };
        return p;
    }
} // namespace tetramesh::test
