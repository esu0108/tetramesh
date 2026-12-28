#include "tetramesh/editing/constraint_table.hpp"

#include <cstdint>

namespace tetramesh::editing
{
    void constraint_changes::apply_to( constrained_mesh& mesh ) const
    {
        constraint_table shared( mesh );
        for ( const auto& [ f, facet ] : faces )
        {
            if ( facet == invalid_index )
                shared.erase_face( f );
            else
                shared.set_face( f, facet );
        }
        for ( const auto& [ k, segment ] : edges )
        {
            if ( segment == removed_segment )
                shared.erase_edge( k );
            else
                shared.set_edge( k, segment );
        }
    }

    const index_t* constraint_table::find_face( const triple& f ) const
    {
        // Saves most lookups.
        const geometry::point_store& store = m_mesh.tr().store();
        if ( store.is_interior( f[ 0 ] ) || store.is_interior( f[ 1 ] ) || store.is_interior( f[ 2 ] ) ) return nullptr;
        if ( m_changes != nullptr )
            if ( const auto it = m_changes->faces.find( f ); it != m_changes->faces.end() )
                return it->second == invalid_index ? nullptr : &it->second;
        const auto it = m_mesh.faces().find( f );
        return it == m_mesh.faces().end() ? nullptr : &it->second;
    }

    const input_segment* constraint_table::find_edge( std::uint64_t k ) const
    {
        const auto [ u, v ] = edge_vertices( k );
        const geometry::point_store& store = m_mesh.tr().store();
        if ( store.is_interior( u ) || store.is_interior( v ) ) return nullptr;
        if ( m_changes != nullptr )
            if ( const auto it = m_changes->edges.find( k ); it != m_changes->edges.end() )
                return it->second == constraint_changes::removed_segment ? nullptr : &it->second;
        const auto it = m_mesh.edges().find( k );
        return it == m_mesh.edges().end() ? nullptr : &it->second;
    }

    void constraint_table::set_face( const triple& f, index_t facet )
    {
        if ( m_changes != nullptr )
            m_changes->faces[ f ] = facet;
        else
            m_mesh.set_face( f, facet );
    }

    void constraint_table::erase_face( const triple& f )
    {
        if ( m_changes != nullptr )
            m_changes->faces[ f ] = invalid_index;
        else
            m_mesh.erase_face( f );
    }

    void constraint_table::set_edge( std::uint64_t k, const input_segment& segment )
    {
        if ( m_changes != nullptr )
            m_changes->edges[ k ] = segment;
        else
            m_mesh.set_edge( k, segment );
    }

    void constraint_table::erase_edge( std::uint64_t k )
    {
        if ( m_changes != nullptr )
            m_changes->edges[ k ] = constraint_changes::removed_segment;
        else
            m_mesh.erase_edge( k );
    }
} // namespace tetramesh::editing
