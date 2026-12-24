#include "tetramesh/surface_facets.hpp"

#include <utility>

namespace tetramesh::detail
{
    surface_facets::surface_facets( const geometry::point_store& points, const surface_mesh_view& surface, bool merge )
        : m_surface( surface ), m_merge( merge )
    {
        if ( !merge ) return;
        m_groups = tetramesh::surface::retriangulate_coplanar( points, surface.triangles, surface.surface_ids,
                                                               surface.segments );
        m_surface_ids = tetramesh::surface::group_surface_ids( m_groups.triangle_groups, m_groups.input_groups,
                                                               surface.surface_ids );
        m_facets = tetramesh::surface::first_triangles( m_groups.triangle_groups );
    }

    void surface_facets::match_edges( const delaunay::triangulation& tr )
    {
        if ( m_merge ) tetramesh::surface::match_inner_edges( tr, m_groups );
    }

    void surface_facets::name_facets( editing::face_map& faces ) const
    {
        if ( !m_merge ) return;
        for ( auto& [ face, facet ] : faces ) facet = m_facets[ facet ];
    }

    std::unordered_set<std::uint64_t> surface_facets::flat_edges() const
    {
        if ( !m_merge ) return {};
        return tetramesh::surface::inner_edges( m_groups.triangles, m_facets );
    }

    void surface_facets::store( tet_mesh& mesh )
    {
        mesh.surface_triangles = std::move( m_groups.triangles );
        mesh.surface_triangle_groups = std::move( m_groups.triangle_groups );
        mesh.input_triangle_groups = std::move( m_groups.input_groups );
    }
} // namespace tetramesh::detail
