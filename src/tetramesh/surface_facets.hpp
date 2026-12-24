#pragma once
// The parts of the input surface that a mesh follows.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/surface/coplanar.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstdint>
#include <span>
#include <unordered_set>
#include <vector>

namespace tetramesh::detail
{
    /// Each input triangle is a facet, or, if they are merged, each group of coplanar
    /// triangles. A facet is named by its first triangle.
    class surface_facets
    {
    public:
        /// The surface must outlive the facets.
        surface_facets( const geometry::point_store& points, const surface_mesh_view& surface, bool merge );

        [[nodiscard]] std::span<const index_t> triangles() const
        {
            return m_merge ? m_groups.triangles : m_surface.triangles;
        }
        /// Per triangle; empty if the input has none.
        [[nodiscard]] std::span<const std::int32_t> surface_ids() const
        {
            return m_merge ? m_surface_ids : m_surface.surface_ids;
        }
        /// The facet of each triangle; empty if each triangle is one.
        [[nodiscard]] std::span<const index_t> facet_of_triangle() const { return m_facets; }

        /// Changes the triangles inside the groups to use edges of the tetrahedralization.
        void match_edges( const delaunay::triangulation& tr );
        /// Replaces the triangle of each face by its facet.
        void name_facets( editing::face_map& faces ) const;
        /// The edges inside the groups (edge keys). They are no constraints.
        [[nodiscard]] std::unordered_set<std::uint64_t> flat_edges() const;

        /// Moves the groups to the mesh. Nothing else can be called afterwards.
        void store( tet_mesh& mesh );

    private:
        const surface_mesh_view& m_surface;
        bool m_merge;
        surface::coplanar_facets m_groups;
        std::vector<std::int32_t> m_surface_ids; // per triangle of the groups
        std::vector<index_t> m_facets;
    };
} // namespace tetramesh::detail
