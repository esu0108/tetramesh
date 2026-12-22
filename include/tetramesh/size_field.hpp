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
        /// Triangles and segments, with everything within `distance` of them. For those of
        /// an input surface, see surface_patch() and segment_patch().
        struct patch
        {
            std::vector<std::array<std::array<double, 3>, 3>> triangles;
            std::vector<std::array<std::array<double, 3>, 2>> segments;
            double distance;
            double size;
        };
        std::vector<ball> balls;
        std::vector<box> boxes;
        std::vector<region> regions;

        /// Size at a point in a region; non-positive, infinite or NaN for none. Must be
        /// callable from several threads at once. Called for the centroids of the
        /// tetrahedra, so details smaller than these can be missed: put a ball, box or patch
        /// there.
        std::function<double( const std::array<double, 3>&, std::int32_t )> function;

        std::vector<patch> patches;
        /// How fast the size may grow around the balls, boxes, patches and regions: at
        /// distance d from one of them, it is at most its size + gradation * d. 0: no limit.
        double gradation = 0;
    };
} // namespace tetramesh
