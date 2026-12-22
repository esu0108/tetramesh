#pragma once
// Local feature size of the input: the radius of the smallest ball at a point that meets
// two parts of it that do not touch each other. In rounded arithmetic; it only limits how
// fine the mesh gets.

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    /// The local floor is at most this times the size field.
    inline constexpr double size_floor_ratio = 0.25;
    /// Work for the size is held to this times the local floor. Without any floor, it can
    /// split the same constraints near a small angle again and again.
    inline constexpr double size_work_floor_ratio = 0.25;

    class feature_field
    {
    public:
        feature_field() = default;
        /// The arguments must outlive the field.
        feature_field( const geometry::point_store& store, std::span<const index_t> triangles );

        /// Per input vertex: the distance to the nearest triangle without it (infinity
        /// for a vertex of no triangle).
        [[nodiscard]] std::vector<double> at_input_vertices( unsigned threads ) const;

        /// The distance to the nearest triangle that shares no vertex with the one
        /// nearest to p. May be infinity above `limit`. Safe for concurrent use.
        [[nodiscard]] double at( const vec& p, double limit ) const;

        /// Nearest among the accepted triangles; invalid_index if there are none.
        [[nodiscard]] index_t nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const;

    private:
        const vec& point( index_t v ) const { return m_store->approx( v ); }
        std::size_t cell_of( double x, std::size_t k ) const;
        // Smallest distance2( triangle ), in growing shells of cells around p; the
        // smallest index of several.
        template <typename Distance2>
        std::pair<double, std::uint32_t> nearest( const vec& p, double limit, Distance2&& distance2 ) const;

        const geometry::point_store* m_store = nullptr;
        std::span<const index_t> m_triangles;
        vec m_lo{};
        double m_cell = 1;
        std::array<std::size_t, 3> m_dim{ 1, 1, 1 };
        std::vector<std::uint32_t> m_first; // per cell: start in m_items
        std::vector<std::uint32_t> m_items; // triangles
    };
} // namespace tetramesh::refine
