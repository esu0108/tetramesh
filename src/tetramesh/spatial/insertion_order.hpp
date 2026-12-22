#pragma once
// Insertion order after Amenta, Choi & Rote 2003 (BRIO, doi:10.1145/777792.777824):
// random rounds that double in size, each along a Morton curve. The same on every
// platform.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"

#include <tetramesh/index.hpp>

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::spatial
{
    /// 21 bits per axis, in the box [ lo, hi ].
    [[nodiscard]] std::uint64_t morton_code( const geometry::point3d& p, const geometry::bounding_box& box ) noexcept;

    /// A permutation of the points. It does not depend on `threads` (0: all hardware
    /// threads).
    [[nodiscard]] std::vector<index_t> brio_order( std::span<const geometry::point3d> points,
                                                   std::uint64_t seed = 0x7E55E7A0ull, unsigned threads = 1 );
} // namespace tetramesh::spatial
