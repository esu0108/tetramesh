#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::surface
{
    /// A surface whose triangles can be replaced. The vertices do not move, and the segments stay.
    /// A triangle keeps its number until it is replaced.
    class editable_surface
    {
    public:
        /// The triangles must not be degenerate.
        explicit editable_surface( const surface_mesh_view& input );

        /// With those that are gone.
        [[nodiscard]] std::size_t triangle_count() const noexcept { return m_triangles.size(); }
        /// False once the triangle was replaced by nothing.
        [[nodiscard]] bool has_triangle( index_t t ) const { return m_triangles[ t ] != gone; }
        [[nodiscard]] const support::triple& triangle( index_t t ) const { return m_triangles[ t ]; }

        [[nodiscard]] std::size_t vertex_count() const noexcept { return m_points.size(); }
        [[nodiscard]] const geometry::point3d& point( index_t v ) const { return m_points[ v ]; }
        /// Whether all triangles of v were replaced by others without v.
        [[nodiscard]] bool is_removed( index_t v ) const;
        [[nodiscard]] std::span<const index_t> triangles_at( index_t v ) const { return m_triangles_at[ v ]; }

        [[nodiscard]] std::span<const std::array<index_t, 2>> segments() const noexcept { return m_segments; }

        /// The other triangle at edge ab of t; invalid_index if there is not exactly one.
        [[nodiscard]] index_t neighbor( index_t t, index_t a, index_t b ) const;
        /// The neighbors of v in the order of its triangles, starting with `first`. Empty if the
        /// triangles form no closed fan with one orientation.
        [[nodiscard]] std::vector<index_t> ring_of( index_t v, index_t first ) const;
        /// Whether a triangle has the edge ab.
        [[nodiscard]] bool has_edge( index_t a, index_t b ) const;
        /// Whether a triangle has these vertices.
        [[nodiscard]] bool has_face( index_t a, index_t b, index_t c ) const;

        /// Whether the triangles `now` could not take the place of the triangles `old`: one is
        /// degenerate, or meets something beyond common vertices and edges. Exact.
        [[nodiscard]] bool has_conflicts( std::span<const index_t> old, std::span<const support::triple> now ) const;
        /// There must be at least as many old ones. now[ i ] gets the number old[ i ].
        void replace( std::span<const index_t> old, std::span<const support::triple> now );

    private:
        static constexpr support::triple gone{ invalid_index, invalid_index, invalid_index };

        [[nodiscard]] geometry::bounding_box box_of( std::span<const index_t> vertices ) const;
        /// Whether t meets the item of the tree. The triangles `ignored` count as gone.
        [[nodiscard]] bool conflicts_with( const support::triple& t, std::size_t item,
                                           std::span<const index_t> ignored ) const;

        std::vector<geometry::point3d> m_points;
        std::vector<support::triple> m_triangles;
        std::vector<std::vector<index_t>> m_triangles_at; ///< each vertex
        std::vector<std::array<index_t, 2>> m_segments;
        std::vector<index_t> m_lone; ///< vertices of no triangle in the input, in ascending order
        /// The items of the tree: the triangles, then the segments, then the lone vertices.
        std::vector<geometry::bounding_box> m_boxes;
        spatial::box_tree m_tree;
    };
} // namespace tetramesh::surface
