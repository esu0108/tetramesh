#include "tetramesh/refine/work_queue.hpp"

#include <algorithm>

namespace tetramesh::refine
{
    using support::sorted;

    void constraint_list::sort()
    {
        std::sort( edges.begin(), edges.end() );
        std::sort( faces.begin(), faces.end() );
    }

    void work_queue::append_tetrahedra( const work_queue& other )
    {
        m_tetrahedra.insert( m_tetrahedra.end(), other.m_tetrahedra.begin(), other.m_tetrahedra.end() );
    }

    void work_queue::push( const constraint_list& constraints )
    {
        for ( const std::uint64_t k : constraints.edges ) m_edges.push( k );
        for ( const triple& f : constraints.faces ) m_faces.push( f );
    }

    std::optional<queued_tetrahedron> work_queue::pop_tetrahedron()
    {
        if ( m_tetrahedra.empty() ) return std::nullopt;
        const queued_tetrahedron first = m_tetrahedra.front();
        m_tetrahedra.pop_front();
        return first;
    }

    void work_queue::clear_constraints()
    {
        m_edges.clear();
        m_faces.clear();
    }

    void work_queue::push_created( index_t t )
    {
        if ( m_mesh.tr().is_ghost( t ) ) return;
        const auto& v = m_mesh.tr().tet( t ).v;
        push( queued_tetrahedron{ t, v } );
        if ( !m_constraints.may_have_edge( v ) ) return;
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const triple f = sorted( support::inward_face( v, i ) );
            if ( m_constraints.has_face( f ) ) m_faces.push( f, t );
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                const std::uint64_t k = edge_key( v[ i ], v[ j ] );
                if ( m_constraints.has_edge( k ) ) m_edges.push( k, t );
            }
        }
    }

    void work_queue::push_all_constraints()
    {
        constraint_list all;
        for ( const auto& [ k, segment ] : m_mesh.edges() ) all.edges.push_back( k );
        for ( const auto& [ f, facet ] : m_mesh.faces() ) all.faces.push_back( f );
        // The order in the hash maps depends on the standard library.
        all.sort();
        push( all );
    }

    void work_queue::clear()
    {
        clear_constraints();
        m_tetrahedra.clear();
    }
} // namespace tetramesh::refine
