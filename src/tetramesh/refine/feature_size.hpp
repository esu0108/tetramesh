#pragma once
// Local feature size of the input: the radius of the smallest ball at a point that meets
// two parts of it that do not touch each other. Only parts in the directions of the tetrahedra
// at the point count, so that a gap between two bodies does not matter for points on them. A
// point just inside a body can still see the other one through its surface. In rounded
// arithmetic; it only limits how fine the mesh gets.

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/refine/meshed_directions.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <tetramesh/index.hpp>

#include <span>
#include <vector>

namespace tetramesh::refine
{
    class feature_field
    {
    public:
        feature_field() = default;
        /// The arguments must outlive the field.
        feature_field( const geometry::point_store& store, std::span<const index_t> triangles, unsigned threads = 1 );

        /// Returns the directions in which triangles count for an input vertex.
        using directions_at = support::function_ref<meshed_directions( index_t )>;
        /// Per input vertex: the distance to the nearest triangle without it (infinity
        /// for a vertex of no triangle).
        [[nodiscard]] std::vector<double> at_input_vertices( directions_at directions, unsigned threads ) const;

        /// The radius of the smallest ball at p that meets two triangles without a common
        /// vertex; infinity from `limit` on. Only triangles in the given directions count. Safe
        /// for concurrent use.
        [[nodiscard]] double at( const vec& p, double limit, const meshed_directions& directions ) const;

        /// Nearest among the accepted triangles; invalid_index if there are none.
        [[nodiscard]] index_t nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const;

    private:
        // Which triangles count for a point.
        struct query
        {
            const vec& p;
            double limit2; // squared distances from here on do not count
            const meshed_directions& directions;
        };

        const vec& point( index_t v ) const { return m_store->approx( v ); }
        double distance2( const vec& p, index_t triangle ) const;
        // The nearest of the accepted triangles.
        spatial::box_tree::nearest_item nearest( const vec& p, double limit2,
                                                 support::function_ref<bool( index_t )> accept ) const;
        // Whether the triangle is in the directions. Much slower than distance2().
        bool counts( const vec& p, const meshed_directions& directions, index_t triangle ) const;
        bool share_vertex( index_t s, index_t t ) const;
        // The squared radius up to which the nearest triangle and one without a common
        // vertex are met; infinity if there are none that count.
        double pair_with_nearest( const query& q ) const;
        // Those that count, from the nearest on.
        std::vector<index_t> counted_triangles( const query& q ) const;

        const geometry::point_store* m_store = nullptr;
        std::span<const index_t> m_triangles;
        spatial::box_tree m_tree;
    };
} // namespace tetramesh::refine
