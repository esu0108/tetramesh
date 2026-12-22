#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <vector>

namespace tetramesh
{
    /// Target edge length. The smallest of the sizes that apply at a point counts.
    struct size_field
    {
        /// 0: none
        double global_size = 0;

        struct ball
        {
            std::array<double, 3> center;
            double radius;
            double size;
        };
        struct box
        {
            std::array<double, 3> min;
            std::array<double, 3> max;
            double size;
        };
        struct region
        {
            std::int32_t region_id;
            double size;
        };
        std::vector<ball> balls;
        std::vector<box> boxes;
        std::vector<region> regions;

        /// Size at a point in a region; non-positive, infinite or NaN for none. Must be
        /// callable from several threads at once.
        std::function<double( const std::array<double, 3>&, std::int32_t )> function;
    };
} // namespace tetramesh
