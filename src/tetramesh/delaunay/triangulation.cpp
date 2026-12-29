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
            m_star_seeds.replace_lost( x, t,
                                       [ & ]( index_t seed )
                                       {
                                           return alive( seed ) && support::place_of( m_tets[ seed ].v, x ) != 4;
                                       } );
        }
    }

    template <typename F>
    index_t triangulation::walk_star( index_t u, std::vector<index_t>& seen, F&& f ) const
    {
        mark_set& mark = scratch().star;
        mark.reset();
        for ( const index_t t : seen ) mark.add( t );
        // Walk through the faces that contain u.
        for ( std::size_t k = 0; k < seen.size(); ++k )
        {
            if ( f( seen[ k ] ) ) return seen[ k ];
            const tetrahedron& t = m_tets[ seen[ k ] ];
            for ( std::size_t i = 0; i < 4; ++i )
                if ( t.v[ i ] != u && mark.add( t.neighbor( i ) ) ) seen.push_back( t.neighbor( i ) );
        }
        return invalid_index;
    }

    template <typename F>
    index_t triangulation::find_at_vertex( index_t u, std::vector<index_t>& seen, F&& f ) const
    {
        seen.clear();
        if ( const index_t t = m_star_seeds.first( u ); t != invalid_index ) seen.push_back( t );
        for ( const index_t t : m_star_seeds.others( u ) ) seen.push_back( t );
        return walk_star( u, seen, f );
    }

    void triangulation::find_other_star_parts( std::span<const index_t> ghosts )
    {
        // Every part has a ghost.
        std::vector<char> in_known_part( 4 * ghosts.size(), 0 );     // per corner
        std::vector<index_t> number( m_tets.size(), invalid_index ); // of a ghost
        for ( std::size_t g = 0; g < ghosts.size(); ++g ) number[ ghosts[ g ] ] = static_cast<index_t>( g );
        std::vector<index_t> part;
        for ( std::size_t g = 0; g < ghosts.size(); ++g )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t v = m_tets[ ghosts[ g ] ].v[ i ];
                if ( v == infinite_vertex || in_known_part[ 4 * g + i ] ) continue;
                part.assign( 1, ghosts[ g ] );
                bool has_first = false;
                walk_star( v, part,
                           [ & ]( index_t t )
                           {
                               has_first = has_first || t == m_star_seeds.first( v );
                               if ( number[ t ] != invalid_index )
                                   in_known_part[ 4 * number[ t ] + support::place_of( m_tets[ t ].v, v ) ] = 1;
                               return false;
                           } );
                if ( !has_first ) m_star_seeds.add_part( v, ghosts[ g ] );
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
        }
        m_vertex_of_point.resize( m_store.size(), invalid_index );
        m_star_seeds.resize( m_store.size() );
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
        }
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
        std::vector<index_t> vop( m_store.size(), invalid_index );
        for ( std::size_t v = 0; v < map.size(); ++v )
        {
            if ( map[ v ] == invalid_index ) continue;
            if ( v < m_vertex_of_point.size() ) vop[ map[ v ] ] = rename( m_vertex_of_point[ v ] );
        }
        m_vertex_of_point = std::move( vop );
        m_star_seeds.rename( map, m_store.size() );
        return map;
    }

    void triangulation::collect_star( index_t u, std::vector<index_t>& out, bool include_ghosts ) const
    {
        find_at_vertex( u, out,
                        []( index_t )
                        {
                            return false;
                        } );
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
        if ( u == v ) return invalid_index;
        return find_at_vertex( u, scratch().edge_walk,
                               [ & ]( index_t t )
                               {
                                   return support::place_of( m_tets[ t ].v, v ) != 4;
                               } );
    }

    bool triangulation::has_face( index_t a, index_t b, index_t c ) const
    {
        if ( a == b || b == c || a == c ) return false;
        const auto has = [ & ]( index_t t )
        {
            const auto& v = m_tets[ t ].v;
            return support::place_of( v, b ) != 4 && support::place_of( v, c ) != 4;
        };
        return find_at_vertex( a, scratch().edge_walk, has ) != invalid_index;
    }

} // namespace tetramesh::delaunay
