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

    /// Two tetrahedra with faces 012 and 013 in the plane z = 0. The point lies in face 013, and
    /// in the circumcircle of the other if `obtuse`, which has an obtuse angle at vertex 2.
    struct faces_in_a_plane
    {
        explicit faces_in_a_plane( bool obtuse )
            : points{ { -1, 0, 0 }, { 1, 0, 0 }, { 0, obtuse ? -0.3 : -3.0, 0 }, { 0, 4, 0 }, { 0, 1, -2 } }
        {
        }
        std::vector<std::array<double, 3>> points;
        std::vector<std::array<index_t, 4>> tetrahedra{ { 0, 1, 2, 4 }, { 1, 0, 3, 4 } };
        std::array<double, 3> point{ 0, 0.5, 0 };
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
