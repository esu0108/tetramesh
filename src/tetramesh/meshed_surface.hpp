#pragma once
// The input as a mesh follows it.

#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstdint>
#include <optional>
#include <span>
#include <unordered_map>
#include <vector>

namespace tetramesh::detail
{
    /// The facets and segments of the input. Each input triangle is a facet, or, if they are
    /// merged, each group of coplanar triangles. A facet is named by its first triangle.
    class meshed_surface
    {
    public:
        /// Merges the facets if `merge`. merge_distance: the tolerance of the planes of `points`,
        /// if they have any. The arrays of the input must outlive this.
        meshed_surface( const surface_mesh_view& input, const geometry::point_store& points, bool merge,
                        double merge_distance );
        /// The one that `mesh` was made from, together with this input.
        meshed_surface( const surface_mesh_view& input, const tet_mesh& mesh );

        [[nodiscard]] const surface_mesh_view& input() const { return m_input; }

        [[nodiscard]] std::span<const index_t> triangles() const
        {
            return is_merged() ? m_triangles : m_input.triangles;
        }
        /// Per triangle; empty if the input has none.
        [[nodiscard]] std::span<const std::int32_t> surface_ids() const
        {
            return is_merged() ? m_surface_ids : m_input.surface_ids;
        }
        /// The facet of each triangle; empty if each triangle is one.
        [[nodiscard]] std::span<const index_t> triangle_facets() const { return m_triangle_facets; }

        /// The input segment between these vertices; nothing if none was given.
        [[nodiscard]] std::optional<index_t> given_segment( const editing::input_segment& segment ) const;

        /// The sides of the facets and the given segments, each once.
        [[nodiscard]] std::vector<constrained::segment> constraint_segments() const;

        /// Moves the facets to `mesh`, which has its points, and lists its edges on given
        /// segments. constraint_edges: those of the mesh. Nothing else can be called afterwards.
        void store( tet_mesh& mesh, const editing::edge_map& constraint_edges );

    private:
        [[nodiscard]] bool is_merged() const { return !m_triangle_facets.empty(); }
        void name_facets();
        void number_given_segments();
        void store_segment_edges( tet_mesh& mesh, const editing::edge_map& constraint_edges ) const;

        surface_mesh_view m_input;
        // Of merged facets; empty otherwise.
        std::vector<index_t> m_triangles;
        std::vector<index_t> m_triangle_groups;
        std::vector<index_t> m_input_groups; // per input triangle
        std::vector<index_t> m_triangle_facets;
        std::vector<std::int32_t> m_surface_ids;
        double m_merge_distance = 0;

        std::unordered_map<std::uint64_t, index_t> m_given_segments; // edge key -> input segment
    };
} // namespace tetramesh::detail
