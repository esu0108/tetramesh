#include "tetramesh/refine/given_up.hpp"

namespace tetramesh::refine
{
    void given_up::merge( const given_up& region )
    {
        m_edges.insert( region.m_edges.begin(), region.m_edges.end() );
        m_faces.insert( region.m_faces.begin(), region.m_faces.end() );
        m_tetrahedra.insert( region.m_tetrahedra );
        m_long_edge_tried.insert( region.m_long_edge_tried.begin(), region.m_long_edge_tried.end() );
    }
} // namespace tetramesh::refine
