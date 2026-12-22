#include "tetramesh/refine/encroachment.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        // Drops the hints of constraints that were split.
        template <typename Hints>
        void limit( Hints& hints, std::size_t live )
        {
            if ( hints.size() > 2 * live + 1024 ) hints = {};
        }
    } // namespace

    void encroachment::hint( std::uint64_t edge, index_t t )
    {
        limit( m_edge_hint, m_mesh.edges.size() );
        m_edge_hint[ edge ] = t;
    }

    void encroachment::hint( const triple& face, index_t t )
    {
        limit( m_face_hint, m_mesh.faces.size() );
        m_face_hint[ face ] = t;
    }

    bool encroachment::counts_for_edge( index_t w ) const
    {
        return w >= m_state.options.given_points && m_mesh.tr.store().kind( w ) == geometry::point_kind::interior;
    }

    bool encroachment::counts_for_face( index_t w, const triple& f ) const
    {
        if ( counts_for_edge( w ) ) return true;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const index_t a = f[ k ], b = f[ ( k + 1 ) % 3 ], c = f[ ( k + 2 ) % 3 ];
            if ( !m_constraints.has_face( support::sorted( { w, a, b } ) ) ) continue;
            // Not across a narrow wedge: the two subfacets would split each other again
            // and again.
            if ( wedge_angle_deg( a, b, c, w ) >= protection_regions::acute_dihedral_deg ) return true;
        }
        return false;
    }

    double encroachment::wedge_angle_deg( index_t a, index_t b, index_t c, index_t w ) const
    {
        const vec origin = m_mesh.position( a );
        const vec e = sub( m_mesh.position( b ), origin );
        const double ee = dot( e, e );
        const auto across_edge = [ & ]( index_t x )
        {
            const vec d = sub( m_mesh.position( x ), origin );
            return sub( d, scale( e, dot( d, e ) / ee ) );
        };
        const vec u = across_edge( c ), v = across_edge( w );
        const double nu = length( u ), nv = length( v );
        if ( !( nu > 0 && nv > 0 ) ) return 0;
        return std::acos( std::clamp( dot( u, v ) / ( nu * nv ), -1.0, 1.0 ) ) * 180.0 / std::numbers::pi;
    }

    bool encroachment::edge_ring( index_t u, index_t v, std::vector<index_t>& out ) const
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        const auto it = m_edge_hint.find( edge_key( u, v ) );
        if ( it == m_edge_hint.end() ) return false;
        const index_t start = it->second;
        if ( start >= tr.slot_count() || !tr.alive( start ) ) return false;
        const auto& first = tr.tet( start ).v;
        if ( !has_vertex( first, u ) || !has_vertex( first, v ) ) return false;
        out.clear();
        // Leave through the face opposite `behind`.
        index_t behind = other_vertex( first, u, v, invalid_index );
        index_t t = start;
        constexpr int longest_ring = 4096;
        for ( std::size_t steps = 0; steps < longest_ring; ++steps )
        {
            if ( !tr.is_ghost( t ) ) out.push_back( t );
            const auto& tet = tr.tet( t );
            const index_t ahead = other_vertex( tet.v, u, v, behind );
            t = tet.adj[ support::place_of( tet.v, behind ) ] >> 2;
            behind = ahead;
            if ( t == start ) return true;
        }
        return false;
    }

    bool encroachment::face_pair( const triple& f, std::vector<index_t>& out ) const
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        const auto it = m_face_hint.find( f );
        if ( it == m_face_hint.end() ) return false;
        const index_t t = it->second;
        if ( t >= tr.slot_count() || !tr.alive( t ) ) return false;
        const auto& tet = tr.tet( t );
        if ( !has_vertex( tet.v, f[ 0 ] ) || !has_vertex( tet.v, f[ 1 ] ) || !has_vertex( tet.v, f[ 2 ] ) )
            return false;
        const index_t opposite = other_vertex( tet.v, f[ 0 ], f[ 1 ], f[ 2 ] );
        const index_t neighbor = tet.adj[ support::place_of( tet.v, opposite ) ] >> 2;
        out.clear();
        if ( !tr.is_ghost( t ) ) out.push_back( t );
        if ( !tr.is_ghost( neighbor ) ) out.push_back( neighbor );
        return true;
    }

    bool encroachment::edge_encroached( index_t u, index_t v )
    {
        if ( m_state.is_protected( u ) && m_state.is_protected( v ) ) return false;
        if ( !edge_ring( u, v, m_around ) ) m_mesh.finite_edge_star( u, v, m_around );
        for ( index_t t : m_around )
        {
            for ( index_t w : opposite_edge( m_mesh.tr.tet( t ).v, u, v ) )
                if ( counts_for_edge( w ) && encroaches( m_mesh.position( w ), u, v ) ) return true;
        }
        return false;
    }

    bool encroachment::face_encroached( const triple& f )
    {
        const auto [ a, b, c ] = f;
        if ( m_state.is_protected( a ) && m_state.is_protected( b ) && m_state.is_protected( c ) ) return false;
        if ( !face_pair( f, m_around ) ) m_mesh.tr.star( a, m_around );
        for ( index_t t : m_around )
        {
            const auto& tv = m_mesh.tr.tet( t ).v;
            if ( !has_vertex( tv, b ) || !has_vertex( tv, c ) ) continue;
            const index_t w = other_vertex( tv, a, b, c );
            if ( counts_for_face( w, f ) && encroaches_triangle( m_mesh.position( w ), m_mesh.position( a ),
                                                                 m_mesh.position( b ), m_mesh.position( c ) ) )
                return true;
        }
        return false;
    }
} // namespace tetramesh::refine
