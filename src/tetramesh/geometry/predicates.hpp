#pragma once
// Exact geometric predicates: a floating-point filter with a proven error bound, then
// exact arithmetic if it does not decide (docs/en/numerics.md). The coordinates must be in
// the guaranteed range below.
// orient2d > 0: a, b, c are counterclockwise.
// orient3d > 0: det[ b - a, c - a, d - a ] > 0.
// incircle > 0: d is inside the circle through a, b, c, if orient2d( a, b, c ) > 0.
// insphere > 0: e is inside the sphere through a, b, c, d, if orient3d( a, b, c, d ) > 0.

#include "tetramesh/geometry/point.hpp"

#include <cstdint>
#include <optional>

namespace tetramesh::geometry
{
    enum class sign : std::int8_t
    {
        negative = -1,
        zero = 0,
        positive = 1
    };

    [[nodiscard]] constexpr sign operator-( sign s ) noexcept
    {
        return static_cast<sign>( -static_cast<int>( s ) );
    }
    [[nodiscard]] constexpr int to_int( sign s ) noexcept
    {
        return static_cast<int>( s );
    }

    /// Other values than 0 outside [ min, max ] could overflow or underflow in the
    /// predicates.
    inline constexpr double max_abs_coordinate = 0x1p+140;
    inline constexpr double min_abs_nonzero_coordinate = 0x1p-100;

    [[nodiscard]] bool in_guaranteed_range( double v ) noexcept;
    [[nodiscard]] bool in_guaranteed_range( const point2d& p ) noexcept;
    [[nodiscard]] bool in_guaranteed_range( const point3d& p ) noexcept;

    [[nodiscard]] sign orient2d( const point2d& a, const point2d& b, const point2d& c );
    [[nodiscard]] sign orient3d( const point3d& a, const point3d& b, const point3d& c, const point3d& d );
    [[nodiscard]] sign incircle( const point2d& a, const point2d& b, const point2d& c, const point2d& d );
    [[nodiscard]] sign insphere( const point3d& a, const point3d& b, const point3d& c, const point3d& d,
                                 const point3d& e );

    // The filters alone: nullopt if they do not decide.
    [[nodiscard]] std::optional<sign> orient2d_filter( const point2d& a, const point2d& b, const point2d& c ) noexcept;
    [[nodiscard]] std::optional<sign> orient3d_filter( const point3d& a, const point3d& b, const point3d& c,
                                                       const point3d& d ) noexcept;
    [[nodiscard]] std::optional<sign> incircle_filter( const point2d& a, const point2d& b, const point2d& c,
                                                       const point2d& d ) noexcept;
    [[nodiscard]] std::optional<sign> insphere_filter( const point3d& a, const point3d& b, const point3d& c,
                                                       const point3d& d, const point3d& e ) noexcept;

    // Exact arithmetic alone.
    [[nodiscard]] sign orient2d_exact( const point2d& a, const point2d& b, const point2d& c );
    [[nodiscard]] sign orient3d_exact( const point3d& a, const point3d& b, const point3d& c, const point3d& d );
    [[nodiscard]] sign incircle_exact( const point2d& a, const point2d& b, const point2d& c, const point2d& d );
    [[nodiscard]] sign insphere_exact( const point3d& a, const point3d& b, const point3d& c, const point3d& d,
                                       const point3d& e );
} // namespace tetramesh::geometry
