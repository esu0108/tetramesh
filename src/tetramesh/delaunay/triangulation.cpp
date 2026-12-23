#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    bool triangulation::is_ghost( index_t t ) const noexcept
    {
        const auto& v = m_tets[ t ].v;
        return v[ 0 ] == infinite_vertex || v[ 1 ] == infinite_vertex || v[ 2 ] == infinite_vertex ||
               v[ 3 ] == infinite_vertex;
    }

    bool triangulation::in_conflict( index_t t, index_t p ) const
    {
        const tetrahedron& tt = m_tets[ t ];
        const std::size_t j = support::place_of( tt.v, infinite_vertex );
        if ( j == 4 ) return insphere_sos( m_store, tt.v[ 0 ], tt.v[ 1 ], tt.v[ 2 ], tt.v[ 3 ], p ) == sign::positive;
        std::array<index_t, 4> w = tt.v;
        w[ j ] = p;
        const sign o = geometry::orient3d( m_store, w[ 0 ], w[ 1 ], w[ 2 ], w[ 3 ] );
        if ( o != sign::zero ) return o == sign::positive;
        // p is in the plane of the hull face.
        std::array<index_t, 3> f{};
        std::size_t k = 0;
        for ( std::size_t i = 0; i < 4; ++i )
            if ( i != j ) f[ k++ ] = tt.v[ i ];
        return incircle_coplanar_sos( m_store, f[ 0 ], f[ 1 ], f[ 2 ], p ) == sign::positive;
    }

    void triangulation::set_vertices( index_t t, const std::array<index_t, 4>& v )
    {
        m_tets[ t ].v = v;
        for ( index_t x : v )
        {
            if ( x == infinite_vertex ) continue;
            if ( x >= m_vertex_tet.size() ) m_vertex_tet.resize( std::size_t{ x } + 1, invalid_index );
            m_vertex_tet[ x ] = t;
        }
    }

    index_t triangulation::allocate( region_context* in_round )
    {
        if ( in_round != nullptr )
        {
            if ( !in_round->free_slots.empty() )
            {
                const index_t t = in_round->free_slots.back();
                in_round->free_slots.pop_back();
                return t;
            }
            if ( in_round->next_slot >= in_round->end_slot ) throw capacity_exceeded{};
            return in_round->next_slot++;
        }
        if ( !m_free.empty() )
        {
            const index_t t = m_free.back();
            m_free.pop_back();
            return t;
        }
        if ( m_tets.size() >= max_tetrahedra ) throw capacity_exceeded{};
        m_tets.push_back( {} );
        m_mark.push_back( 0 );
        return static_cast<index_t>( m_tets.size() - 1 );
    }

    void triangulation::release( index_t t, region_context* in_round )
    {
        m_tets[ t ].v[ 0 ] = invalid_index;
        if ( in_round != nullptr )
            in_round->free_slots.push_back( t );
        else
            m_free.push_back( t );
    }

    void triangulation::begin_round( std::span<region_context> regions, std::span<const std::size_t> tetrahedron_slots,
                                     std::span<const std::size_t> point_slots,
                                     std::span<const std::size_t> segment_slots,
                                     std::span<const std::size_t> facet_slots )
    {
        std::size_t total = m_tets.size();
        for ( const std::size_t n : tetrahedron_slots ) total += n;
        if ( total >= max_tetrahedra + m_free.size() ) throw std::length_error( "triangulation: too many tetrahedra" );
        const std::vector<geometry::point_block> blocks =
            m_store.reserve_blocks( point_slots, segment_slots, facet_slots );
        // Exactly the slots needed, not twice the size.
        {
            std::size_t wanted = 0;
            for ( const std::size_t n : tetrahedron_slots ) wanted += n;
            const std::size_t fresh = wanted > m_free.size() ? wanted - m_free.size() : 0;
            support::grow_capacity( m_tets, m_tets.size() + fresh );
        }
        for ( std::size_t k = 0; k < regions.size(); ++k )
        {
            region_context& r = regions[ k ];
            // Free slots first, then a new block.
            const std::size_t reuse = std::min( tetrahedron_slots[ k ], m_free.size() );
            r.free_slots.assign( m_free.end() - static_cast<std::ptrdiff_t>( reuse ), m_free.end() );
            m_free.resize( m_free.size() - reuse );
            r.next_slot = static_cast<index_t>( m_tets.size() );
            m_tets.resize( m_tets.size() + tetrahedron_slots[ k ] - reuse );
            for ( index_t t = r.next_slot; t < m_tets.size(); ++t ) m_tets[ t ].v[ 0 ] = invalid_index;
            r.end_slot = static_cast<index_t>( m_tets.size() );
            r.points = blocks[ k ];
            r.hint = invalid_index;
            r.inserted = 0;
        }
        support::grow_to( m_mark, m_tets.size(), std::uint32_t{ 0 } );
        m_vertex_of_point.resize( m_store.size(), invalid_index );
        m_vertex_tet.resize( m_store.size(), invalid_index );
    }

    void triangulation::end_round( std::span<region_context> regions )
    {
        for ( region_context& r : regions )
        {
            m_free.insert( m_free.end(), r.free_slots.begin(), r.free_slots.end() );
            // allocate() takes them from the back.
            for ( index_t t = r.end_slot; t > r.next_slot; --t ) m_free.push_back( t - 1 );
            r.free_slots.clear();
            r.next_slot = r.end_slot;
            m_stats.inserted_points += r.inserted;
            if ( r.hint != invalid_index && alive( r.hint ) ) m_hint = r.hint;
        }
        m_cavity_vertices_valid = false;
        m_cavity_vertices.clear();
    }

    std::vector<index_t> triangulation::compact_vertices()
    {
        std::vector<index_t> map = m_store.compact();
        auto rename = [ & ]( index_t v )
        {
            return v == infinite_vertex || v == invalid_index ? v : map[ v ];
        };
        for ( tetrahedron& t : m_tets )
        {
            if ( t.v[ 0 ] == invalid_index ) continue;
            for ( index_t& v : t.v ) v = rename( v );
        }
        std::vector<index_t> vop( m_store.size(), invalid_index ), vt( m_store.size(), invalid_index );
        for ( std::size_t v = 0; v < map.size(); ++v )
        {
            if ( map[ v ] == invalid_index ) continue;
            if ( v < m_vertex_of_point.size() ) vop[ map[ v ] ] = rename( m_vertex_of_point[ v ] );
            if ( v < m_vertex_tet.size() ) vt[ map[ v ] ] = m_vertex_tet[ v ];
        }
        m_vertex_of_point = std::move( vop );
        m_vertex_tet = std::move( vt );
        if ( m_last_inserted != invalid_index && m_last_inserted < map.size() )
            m_last_inserted = map[ m_last_inserted ];
        m_cavity_vertices_valid = false;
        m_cavity_vertices.clear();
        return map;
    }

    index_t triangulation::nearby_tetrahedron( const point3d& q, index_t from ) const
    {
        if ( from >= m_tets.size() || !alive( from ) || is_ghost( from ) ) return invalid_index;
        index_t t = from;
        std::uint64_t rng = 0x2545F4914F6CDD1Dull;
        for ( std::size_t steps = 0; steps < 4 * m_tets.size() + 64; ++steps )
        {
            const auto& tt = m_tets[ t ];
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            std::size_t exit_face = 4; // 4: none
            for ( std::size_t k = 0; k < 4 && exit_face == 4; ++k )
            {
                const std::size_t i = ( rng + k ) & 3u;
                const auto f = support::inward_face( tt.v, i );
                const point3d& a = m_store.approx( f[ 0 ] );
                const point3d& b = m_store.approx( f[ 1 ] );
                const point3d& d = m_store.approx( f[ 2 ] );
                if ( geometry::orient3d( a, b, d, q ) == sign::negative ) exit_face = i;
            }
            if ( exit_face == 4 ) return t;
            const index_t nb = tt.neighbor( exit_face );
            if ( is_ghost( nb ) ) return invalid_index;
            t = nb;
        }
        return t;
    }

    void triangulation::collect_star( index_t u, std::vector<index_t>& out, bool include_ghosts ) const
    {
        out.clear();
        const index_t start = incident_tetrahedron( u );
        if ( start == invalid_index ) return;
        auto& sc = scratch();
        mark_set& mark = sc.star;
        mark.reset();
        // Walk through the faces that contain u.
        std::vector<index_t>& seen = out;
        seen.push_back( start );
        mark.add( start );
        for ( std::size_t k = 0; k < seen.size(); ++k )
        {
            const tetrahedron& t = m_tets[ seen[ k ] ];
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( t.v[ i ] == u ) continue;
                const index_t n = t.neighbor( i );
                if ( mark.add( n ) ) seen.push_back( n );
            }
        }
        if ( !include_ghosts )
        {
            out.erase( std::remove_if( out.begin(), out.end(),
                                       [ & ]( index_t t )
                                       {
                                           return is_ghost( t );
                                       } ),
                       out.end() );
        }
    }

    void triangulation::star( index_t u, std::vector<index_t>& out ) const
    {
        collect_star( u, out, false );
    }
    void triangulation::star_with_ghosts( index_t u, std::vector<index_t>& out ) const
    {
        collect_star( u, out, true );
    }

    void triangulation::neighbors( index_t u, std::vector<index_t>& out ) const
    {
        std::vector<index_t> tets;
        collect_star( u, tets, true );
        out.clear();
        for ( index_t t : tets )
            for ( index_t v : m_tets[ t ].v )
                if ( v != u && v != infinite_vertex ) out.push_back( v );
        std::sort( out.begin(), out.end() );
        out.erase( std::unique( out.begin(), out.end() ), out.end() );
    }

    index_t triangulation::tetrahedron_at_edge( index_t u, index_t v ) const
    {
        const index_t start = u == v ? invalid_index : incident_tetrahedron( u );
        if ( start == invalid_index ) return invalid_index;
        auto& sc = scratch();
        mark_set& mark = sc.star;
        mark.reset();
        std::vector<index_t>& seen = sc.edge_walk;
        seen.clear();
        seen.push_back( start );
        mark.add( start );
        for ( std::size_t k = 0; k < seen.size(); ++k )
        {
            const tetrahedron& t = m_tets[ seen[ k ] ];
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t w = t.v[ i ];
                if ( w == v ) return seen[ k ];
                if ( w == u ) continue;
                const index_t n = t.neighbor( i );
                if ( mark.add( n ) ) seen.push_back( n );
            }
        }
        return invalid_index;
    }

    bool triangulation::has_face( index_t a, index_t b, index_t c ) const
    {
        const index_t start = a == b || b == c || a == c ? invalid_index : incident_tetrahedron( a );
        if ( start == invalid_index ) return false;
        auto& sc = scratch();
        mark_set& mark = sc.star;
        mark.reset();
        std::vector<index_t>& seen = sc.edge_walk;
        seen.clear();
        seen.push_back( start );
        mark.add( start );
        for ( std::size_t k = 0; k < seen.size(); ++k )
        {
            const tetrahedron& t = m_tets[ seen[ k ] ];
            const auto& v = t.v;
            const bool hb = v[ 0 ] == b || v[ 1 ] == b || v[ 2 ] == b || v[ 3 ] == b;
            const bool hc = v[ 0 ] == c || v[ 1 ] == c || v[ 2 ] == c || v[ 3 ] == c;
            if ( hb && hc ) return true;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( v[ i ] == a ) continue;
                const index_t n = t.neighbor( i );
                if ( mark.add( n ) ) seen.push_back( n );
            }
        }
        return false;
    }

    index_t triangulation::locate( index_t p )
    {
        index_t t = m_hint;
        const std::size_t limit = 4 * m_tets.size() + 64;
        std::size_t steps = 0;
        while ( !is_ghost( t ) )
        {
            const tetrahedron& tt = m_tets[ t ];
            const std::uint64_t start = next_random( m_rng );
            bool moved = false;
            for ( std::size_t k = 0; k < 4; ++k )
            {
                const std::size_t i = ( start + k ) & 3u;
                std::array<index_t, 4> w = tt.v;
                w[ i ] = p;
                if ( geometry::orient3d( m_store, w[ 0 ], w[ 1 ], w[ 2 ], w[ 3 ] ) == sign::negative )
                {
                    t = tt.neighbor( i );
                    moved = true;
                    break;
                }
            }
            ++m_stats.walk_steps;
            if ( !moved ) return t;
            if ( ++steps > limit )
            {
                // Not expected to happen.
                ++m_stats.walk_fallbacks;
                for ( index_t s = 0; s < m_tets.size(); ++s )
                {
                    if ( !alive( s ) || is_ghost( s ) ) continue;
                    const tetrahedron& st = m_tets[ s ];
                    bool inside = true;
                    for ( std::size_t i = 0; i < 4 && inside; ++i )
                    {
                        std::array<index_t, 4> w = st.v;
                        w[ i ] = p;
                        inside = geometry::orient3d( m_store, w[ 0 ], w[ 1 ], w[ 2 ], w[ 3 ] ) != sign::negative;
                    }
                    if ( inside ) return s;
                }
                for ( index_t s = 0; s < m_tets.size(); ++s )
                {
                    if ( alive( s ) && is_ghost( s ) && in_conflict( s, p ) ) return s;
                }
                assert( false && "point location failed" );
                return t;
            }
        }
        return t;
    }

    void triangulation::insert( index_t p )
    {
        const index_t start = locate( p );

        if ( !is_ghost( start ) )
        {
            for ( index_t v : m_tets[ start ].v )
            {
                if ( geometry::same_point( m_store, v, p ) )
                {
                    m_vertex_of_point[ p ] = v;
                    ++m_stats.duplicate_points;
                    return;
                }
            }
        }
        grow_cavity( p, start );
        fill_cavity( p );
        m_vertex_of_point[ p ] = p;
        ++m_stats.inserted_points;
    }

    void triangulation::grow_cavity( index_t p, index_t start )
    {
        assert( in_conflict( start, p ) );
        if ( m_epoch >= 0xFFFFFFF0u )
        {
            std::fill( m_mark.begin(), m_mark.end(), 0u );
            m_epoch = 0;
        }
        m_epoch += 2;
        const std::uint32_t in_cavity = m_epoch;
        const std::uint32_t outside = m_epoch + 1;
        m_cavity.clear();
        m_boundary.clear();
        m_stack.clear();
        m_stack.push_back( start );
        m_mark[ start ] = in_cavity;
        while ( !m_stack.empty() )
        {
            const index_t c = m_stack.back();
            m_stack.pop_back();
            m_cavity.push_back( c );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t e = m_tets[ c ].adj[ i ];
                const index_t n = tet_of( e );
                if ( m_mark[ n ] == in_cavity ) continue;
                if ( m_mark[ n ] != outside && in_conflict( n, p ) )
                {
                    m_mark[ n ] = in_cavity;
                    m_stack.push_back( n );
                    continue;
                }
                m_mark[ n ] = outside;
                boundary_face b{ m_tets[ c ].v, i, e };
                b.v[ i ] = p;
                m_boundary.push_back( b );
            }
        }
        m_stats.cavity_tetrahedra += m_cavity.size();
        m_stats.max_cavity_tetrahedra = std::max( m_stats.max_cavity_tetrahedra, m_cavity.size() );
    }

    void triangulation::fill_cavity( index_t p )
    {
        m_cavity_vertices_valid = false;
        m_last_inserted = p;
        for ( index_t c : m_cavity ) release( c );
        m_links.clear();
        index_t finite_hint = invalid_index;
        for ( const boundary_face& b : m_boundary )
        {
            const index_t nt = allocate();
            m_tets[ nt ].v = b.v;
            link( encode( nt, b.p_index ), b.outer );
            // Each other face joins p to an edge of the boundary face.
            for ( std::size_t k = 0; k < 4; ++k )
            {
                if ( k == b.p_index ) continue;
                const std::size_t i = first_other( k, b.p_index ), j = 6 - k - b.p_index - i;
                const index_t x = b.v[ i ], y = b.v[ j ];
                m_links.push_back( { std::min( x, y ), std::max( x, y ), encode( nt, k ) } );
            }
            if ( finite_hint == invalid_index && !is_ghost( nt ) ) finite_hint = nt;
            for ( index_t v : b.v )
                if ( v != infinite_vertex ) m_vertex_tet[ v ] = nt;
        }
        std::sort( m_links.begin(), m_links.end(),
                   []( const pending_link& a, const pending_link& b )
                   {
                       return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
                   } );
        assert( m_links.size() % 2 == 0 );
        for ( std::size_t i = 0; i + 1 < m_links.size(); i += 2 )
        {
            assert( m_links[ i ].lo == m_links[ i + 1 ].lo && m_links[ i ].hi == m_links[ i + 1 ].hi );
            link( m_links[ i ].face, m_links[ i + 1 ].face );
        }
        assert( finite_hint != invalid_index );
        m_hint = finite_hint;
    }
} // namespace tetramesh::delaunay
