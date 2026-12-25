#include "tetramesh/refine/work_queue.hpp"

#include <algorithm>

namespace tetramesh::refine
{
    using support::sorted;

    void constraint_list::append( const constraint_list& other )
    {
        edges.insert( edges.end(), other.edges.begin(), other.edges.end() );
        faces.insert( faces.end(), other.faces.begin(), other.faces.end() );
    }

    void constraint_list::sort_unique()
    {
        const auto tidy = []( auto& list )
        {
            std::sort( list.begin(), list.end() );
            list.erase( std::unique( list.begin(), list.end() ), list.end() );
        };
        tidy( edges );
        tidy( faces );
    }

    void work_queue::append_tetrahedra( const work_queue& other )
    {
        m_tetrahedra.insert( m_tetrahedra.end(), other.m_tetrahedra.begin(), other.m_tetrahedra.end() );
    }

    void work_queue::push_created( index_t t )
    {
        if ( m_mesh.tr.is_ghost( t ) ) return;
        const auto& v = m_mesh.tr.tet( t ).v;
        if ( m_mesh.meshed[ t ] ) push( queued_tetrahedron{ t, v } );
        if ( !m_constraints.may_have_edge( v ) ) return;
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const triple f = sorted( support::inward_face( v, i ) );
            if ( m_constraints.has_face( f ) )
            {
                push( f );
                m_hints.hint( f, t );
            }
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                const std::uint64_t k = edge_key( v[ i ], v[ j ] );
                if ( m_constraints.has_edge( k ) )
                {
                    push( k );
                    m_hints.hint( k, t );
                }
            }
        }
    }

    void work_queue::push_all_constraints()
    {
        for ( const auto& [ k, segment ] : m_mesh.edges ) push( k );
        for ( const auto& [ f, facet ] : m_mesh.faces ) push( f );
        // The order in the hash maps depends on the standard library.
        m_waiting.sort_unique();
    }

    void work_queue::clear()
    {
        clear_constraints();
        m_tetrahedra.clear();
    }
} // namespace tetramesh::refine
