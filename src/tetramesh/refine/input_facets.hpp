#pragma once
// The input facets: a triangle each, or groups of coplanar triangles. A point on a facet
// is stored relative to one of its triangles.

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/editing/triangle_chart.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    /// The point A + t (B - A) + s (C - A) in the input triangle ABC.
    struct facet_position
    {
        std::array<index_t, 3> triangle;
        triangle_parameters parameters{};
        bool inside = false;
    };

    class input_facets
    {
    public:
        /// triangle_facets: facet of each triangle (empty: each its own). The arguments
        /// must outlive this; `field` may be filled later.
        input_facets( const geometry::point_store& store, std::span<const index_t> triangles,
                      std::span<const index_t> triangle_facets, const feature_field& field );

        /// Whether some facet has several triangles.
        [[nodiscard]] bool grouped() const noexcept { return m_grouped; }

        /// Whether the segment is a side of the facet.
        [[nodiscard]] bool borders( index_t facet, const input_segment& segment ) const;

        /// The projection of x, in the triangle of the facet that contains it or is
        /// nearest.
        [[nodiscard]] facet_position locate( index_t facet, const vec& x ) const;

    private:
        [[nodiscard]] bool several_triangles( index_t facet ) const
        {
            return facet < m_several.size() && m_several[ facet ];
        }
        [[nodiscard]] index_t nearest_triangle( index_t facet, const vec& x ) const;
        [[nodiscard]] const vec& position( index_t v ) const { return m_store.approx( v ); }

        const geometry::point_store& m_store;
        std::span<const index_t> m_triangles;
        std::span<const index_t> m_triangle_facets;
        const feature_field& m_field;
        bool m_grouped = false;
        std::vector<char> m_several;                                         // per facet
        std::unordered_map<std::uint64_t, std::array<index_t, 2>> m_borders; // input edge -> its facets
    };
} // namespace tetramesh::refine
