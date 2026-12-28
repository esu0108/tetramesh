#include "tetramesh/delaunay/triangulation.hpp"

#include "tetramesh/delaunay/triangulation_detail.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using geometry::sign;
    using namespace triangulation_detail;

    namespace
    {
        constexpr std::size_t max_changes = 256;
    } // namespace

    void triangulation::make_star_shaped( index_t p, index_t start )
    {
        const auto has_uncertain_signs = [ & ]( index_t t )
        {
            return m_store.any_uncertain( m_tets[ t ].v );
        };
        if ( !( m_store.uncertainty( p ) > 0 ) && std::ranges::none_of( m_cavity, has_uncertain_signs ) ) return;

        m_removed.clear();
        for ( std::size_t changes = 0; fix_hidden_face( p, start ) || fix_enclosed_vertex( p ); ++changes )
        {
            if ( changes == max_changes ) throw contradicting_signs();
            keep_connected_cavity( start );
        }
        m_boundary.clear();
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
                if ( m_mark[ m_tets[ c ].neighbor( i ) ] != in_cavity() ) add_boundary_face( c, i, p );
    }

    bool triangulation::contains( index_t t, index_t p ) const
    {
        for ( std::size_t i = 0; i < 4; ++i )
        {
            std::array<index_t, 4> v = m_tets[ t ].v;
            v[ i ] = p;
            if ( geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::negative ) return false;
        }
        return true;
    }

    bool triangulation::fix_hidden_face( index_t p, index_t start )
    {
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t n = m_tets[ c ].neighbor( i );
                if ( m_mark[ n ] == in_cavity() ) continue;
                std::array<index_t, 4> v = m_tets[ c ].v;
                v[ i ] = p;
                if ( support::place_of( v, infinite_vertex ) < 4 ||
                     geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::positive )
                    continue;
                // A ghost needs the tetrahedron below its hull face, because p is in the plane of the
                // face. If that one was left out before, p is beside the face, and the ghost goes
                // too: to take it back would never end.
                const bool was_removed = std::ranges::find( m_removed, n ) != m_removed.end();
                const bool must_stay = is_ghost( c ) ? c == start || !was_removed : contains( c, p );
                if ( must_stay )
                {
                    m_mark[ n ] = in_cavity();
                    m_cavity.push_back( n );
                }
                else
                {
                    m_mark[ c ] = outside();
                    m_removed.push_back( c );
                }
                return true;
            }
        return false;
    }

    bool triangulation::fix_enclosed_vertex( index_t p )
    {
        std::vector<index_t> on_boundary;
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( m_mark[ m_tets[ c ].neighbor( i ) ] == in_cavity() ) continue;
                for ( std::size_t k = 0; k < 4; ++k )
                    if ( k != i ) on_boundary.push_back( m_tets[ c ].v[ k ] );
            }
        std::sort( on_boundary.begin(), on_boundary.end() );
        for ( const index_t c : m_cavity )
        {
            const auto& v = m_tets[ c ].v;
            const bool all_there =
                std::all_of( v.begin(), v.end(),
                             [ & ]( index_t x )
                             {
                                 return std::binary_search( on_boundary.begin(), on_boundary.end(), x );
                             } );
            if ( all_there || is_ghost( c ) || contains( c, p ) ) continue;
            m_mark[ c ] = outside();
            m_removed.push_back( c );
            return true;
        }
        return false;
    }

    void triangulation::keep_connected_cavity( index_t start )
    {
        std::vector<index_t> connected;
        // Marks what was reached as outside for now.
        const auto visit = [ & ]( index_t t )
        {
            if ( m_mark[ t ] != in_cavity() ) return;
            m_mark[ t ] = outside();
            connected.push_back( t );
        };
        visit( start );
        for ( std::size_t k = 0; k < connected.size(); ++k )
            for ( std::size_t i = 0; i < 4; ++i ) visit( m_tets[ connected[ k ] ].neighbor( i ) );
        for ( const index_t t : m_cavity ) m_mark[ t ] = outside();
        for ( const index_t t : connected ) m_mark[ t ] = in_cavity();
        m_cavity = std::move( connected );
    }
} // namespace tetramesh::delaunay
