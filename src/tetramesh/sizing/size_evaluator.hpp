#pragma once

#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/sizing/region_borders.hpp"
#include "tetramesh/sizing/shapes.hpp"

#include <tetramesh/size_field.hpp>

#include <cstdint>
#include <span>
#include <variant>
#include <vector>

namespace tetramesh::sizing
{
    /// Evaluates a size field. Infinity: no size.
    class size_evaluator
    {
    public:
        /// The field must outlive this object. Without the borders between the regions, the
        /// size does not grow slowly around them.
        explicit size_evaluator( const size_field& field, std::span<const region_border> borders = {} );

        [[nodiscard]] double global_size() const noexcept { return m_field.global_size; }

        /// The size at p.
        [[nodiscard]] double at( const geometry::point3d& p, std::int32_t region_id ) const;

        /// The largest edge length for a tetrahedron: the smallest of the size at its
        /// centroid and those of the balls, boxes and patches that it meets.
        [[nodiscard]] double of_tetrahedron( const geometry::tetrahedron_corners& corners,
                                             std::int32_t region_id ) const;

        /// The size that a mesh can have at p: at(), but with a gradation of at most 1.
        [[nodiscard]] double graded( const geometry::point3d& p, std::int32_t region_id ) const;

        /// The part of the integral of 1 / size^3 that random samples of at() miss: around
        /// the balls, boxes and patches, and in those with a volume below sampled_volume.
        [[nodiscard]] double density_missed_by_samples( double sampled_volume ) const;

    private:
        struct part
        {
            std::variant<ball, box, triangle_layer> shape;
            double size;
        };

        void add_borders( std::span<const region_border> borders );

        // The global size, that of the region and that of the function.
        [[nodiscard]] double without_parts( const geometry::point3d& p, std::int32_t region_id ) const;
        // The smallest of h and, for each part and border, size + slope * distance.
        [[nodiscard]] double growing( const geometry::point3d& p, double h, double slope ) const;

        const size_field& m_field;
        std::vector<part> m_parts;
        std::vector<part> m_borders; // of the regions with a size, to larger sizes
    };
} // namespace tetramesh::sizing
