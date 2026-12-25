#pragma once
// Which region the points belong to where bodies overlap.

#include "tetramesh/arrangement/winding_number.hpp"
#include "tetramesh/arrangement/working_surface.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::combine
{
    using namespace arrangement;

    /// No value: outside, or cut out.
    using region = std::optional<std::int32_t>;

    /// The regions on both sides of a triangle. Its normal points from behind to ahead.
    struct side_regions
    {
        region behind;
        region ahead;
    };

    /// Where bodies overlap, a point belongs to the last one that contains it.
    class body_spaces
    {
    public:
        /// `bodies` of the surface are indices into the regions. Triangles must not meet
        /// beyond the vertices they share, but there may be copies.
        body_spaces( const working_surface& s, std::span<const region> regions );
        body_spaces( const body_spaces& ) = delete;
        body_spaces& operator=( const body_spaces& ) = delete;

        /// Not for points on the surface.
        [[nodiscard]] region at( const geometry::point3d& p ) const;

        struct boundary_triangle
        {
            index_t triangle; ///< of the surface; that of the last body, if there are copies
            side_regions sides;
        };
        /// The triangles between different regions, in the order of the surface.
        [[nodiscard]] std::vector<boundary_triangle> boundary() const;

    private:
        // Triangles with the same vertices.
        struct face
        {
            triple corners;   // as the triangle that stands for all
            index_t triangle; // that of the last body
            struct use
            {
                index_t body;
                bool same_orientation; // as the corners
                std::size_t place;     // in the list of the body
                friend bool operator==( const use& a, const use& b )
                {
                    return a.body == b.body && a.same_orientation == b.same_orientation;
                }
            };
            std::vector<use> uses; // by body
        };
        struct body_surface
        {
            region id;
            geometry::bounding_box box;
            std::vector<triple> triangles;
            std::vector<int> weights;
            std::optional<winding_number> winding; // refers to the triangles and weights
        };

        void add_face( const working_surface& s, const std::vector<index_t>& copies );
        [[nodiscard]] winding_number::both_sides winding_beside( const face& f, index_t body ) const;
        [[nodiscard]] side_regions sides_of( const face& f ) const;

        std::vector<geometry::point3d> m_points;
        std::vector<face> m_faces;
        std::vector<body_surface> m_bodies;
    };
} // namespace tetramesh::combine
