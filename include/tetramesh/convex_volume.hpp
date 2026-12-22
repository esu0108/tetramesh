#pragma once

#include <tetramesh/result.hpp>

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh
{
    /// The points x with dot( normal, x ) <= offset for all sides. It need not be bounded.
    struct convex_volume
    {
        struct side
        {
            /// Points outward. Any length except 0.
            std::array<double, 3> normal;
            double offset;
        };
        std::vector<side> sides;
    };

    /// A box along the coordinate axes. Errors: invalid_input (min not below max, not
    /// finite).
    [[nodiscard]] result<convex_volume> box_volume( const std::array<double, 3>& min,
                                                    const std::array<double, 3>& max );

    /// A prism: a flat convex polygon, in either orientation, extended by `depth` on both
    /// sides. Errors: invalid_input (not convex, without area, depth not positive).
    [[nodiscard]] result<convex_volume> prism_volume( std::span<const std::array<double, 3>> polygon, double depth );

    /// A cylinder, extended by `depth` from the center in both directions of the axis. The
    /// circle is approximated by a regular polygon with its corners on it. Errors:
    /// invalid_input (axis zero, radius or depth not positive, fewer than 3 corners).
    [[nodiscard]] result<convex_volume> cylinder_volume( const std::array<double, 3>& center,
                                                         const std::array<double, 3>& axis, double radius, double depth,
                                                         std::size_t corners = 32 );
} // namespace tetramesh
