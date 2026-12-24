#pragma once
// Local feature size of the input: the radius of the smallest ball at a point that meets
// two parts of it that do not touch each other. In rounded arithmetic; it only limits how
// fine the mesh gets.

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/refine/geometry.hpp"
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

        /// Per input vertex: the distance to the nearest triangle without it (infinity
        /// for a vertex of no triangle).
        [[nodiscard]] std::vector<double> at_input_vertices( unsigned threads ) const;

        /// The radius of the smallest ball at p that meets two triangles without a common
        /// vertex; infinity from `limit` on. Safe for concurrent use.
        [[nodiscard]] double at( const vec& p, double limit ) const;

        /// Nearest among the accepted triangles; invalid_index if there are none.
        [[nodiscard]] index_t nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const;

    private:
        const vec& point( index_t v ) const { return m_store->approx( v ); }
        double distance2( const vec& p, index_t triangle ) const;
        bool share_vertex( index_t s, index_t t ) const;
        // The squared radius up to which the nearest triangle and one without a common
        // vertex are met; infinity from `limit` on.
        double pair_with_nearest( const vec& p, double limit ) const;
        // Those with a squared distance below limit2, from the nearest on.
        std::vector<index_t> triangles_within( const vec& p, double limit2 ) const;

        const geometry::point_store* m_store = nullptr;
        std::span<const index_t> m_triangles;
        spatial::box_tree m_tree;
    };
} // namespace tetramesh::refine
