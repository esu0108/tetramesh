#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    namespace
    {
        // Sorted vertices, and the parity of the permutation that sorts them.
        struct face_key
        {
            std::array<index_t, 3> s;
            bool odd;
        };

        face_key make_face_key( std::array<index_t, 3> f ) noexcept
        {
            bool odd = false;
            if ( f[ 0 ] > f[ 1 ] )
            {
                std::swap( f[ 0 ], f[ 1 ] );
                odd = !odd;
            }
            if ( f[ 1 ] > f[ 2 ] )
            {
                std::swap( f[ 1 ], f[ 2 ] );
                odd = !odd;
            }
            if ( f[ 0 ] > f[ 1 ] )
            {
                std::swap( f[ 0 ], f[ 1 ] );
                odd = !odd;
            }
            return { f, odd };
        }

        bool contains_infinite( const std::array<index_t, 4>& v )
        {
            return v[ 0 ] == infinite_vertex || v[ 1 ] == infinite_vertex || v[ 2 ] == infinite_vertex ||
                   v[ 3 ] == infinite_vertex;
        }
    } // namespace

    // The steps of replace_tetrahedra(): prepare() checks, commit() changes.
    class triangulation::replacement
    {
    public:
        replacement( triangulation& tr, std::span<const index_t> region,
                     std::span<const std::array<index_t, 4>> new_tets, index_t removed_vertex )
            : m_tr( tr ), m_region( region ), m_new_tets( new_tets ), m_removed_vertex( removed_vertex ),
              m_table( scratch().replace_table )
        {
        }

        // See failure() if it returns false.
        bool prepare()
        {
            return collect_region() && collect_new_faces() && pair_faces() && link_faces() && check_ghosts() &&
                   check_vertices();
        }
        [[nodiscard]] std::string& failure() noexcept { return m_failure; }

        result<void> commit( std::vector<index_t>* created, region_context* in_round );

    private:
        // A boundary face of the region or a face of a new tetrahedron. Each must match
        // exactly one other: with the same orientation if that is a boundary face, else
        // with the opposite one.
        struct entry
        {
            std::array<index_t, 3> key;
            bool odd;
            bool boundary;
            index_t ref; // encoded: the outer neighbor (boundary) or the new face
        };
        struct link
        {
            bool boundary;
            index_t first;  // encoded
            index_t second; // encoded
        };

        bool collect_region();
        bool collect_new_faces();
        bool pair_faces();
        bool link_faces();
        bool check_ghosts();
        bool check_vertices();
        bool allocate_slots( region_context* in_round );
        void rewire();

        bool fail( std::string message )
        {
            m_failure = "replace_tetrahedra: " + std::move( message );
            return false;
        }

        [[nodiscard]] std::size_t slot_of( const std::array<index_t, 3>& k ) const
        {
            const std::size_t mask = m_table.size() - 1;
            std::size_t i = support::triple_hash{}( k )&mask;
            while ( m_table[ i ] >= 0 && m_entries[ static_cast<std::size_t>( m_table[ i ] ) ].key != k )
                i = ( i + 1 ) & mask;
            return i;
        }

        triangulation& m_tr;
        std::span<const index_t> m_region;
        std::span<const std::array<index_t, 4>> m_new_tets;
        index_t m_removed_vertex;
        std::string m_failure;

        // Regions are small: sorted vectors instead of hash tables.
        std::vector<index_t> m_region_vertices;
        std::vector<entry> m_entries;
        std::vector<std::array<index_t, 3>> m_ghost_faces;
        std::vector<std::int32_t>& m_table;
        std::vector<std::int32_t> m_partner;
        std::vector<link> m_links;
        std::vector<index_t> m_ids;
    };

    result<void> triangulation::replace_tetrahedra( std::span<const index_t> region,
                                                    std::span<const std::array<index_t, 4>> new_tets,
                                                    std::vector<index_t>* created, region_context* in_round,
                                                    index_t removed_vertex )
    {
        replacement r( *this, region, new_tets, removed_vertex );
        if ( !r.prepare() ) return error{ error_code::invalid_input, std::move( r.failure() ) };
        return r.commit( created, in_round );
    }

    bool triangulation::replacement::collect_region()
    {
        std::vector<index_t> in_region( m_region.begin(), m_region.end() );
        std::sort( in_region.begin(), in_region.end() );
        if ( std::adjacent_find( in_region.begin(), in_region.end() ) != in_region.end() )
            return fail( "duplicate region tetrahedra" );
        for ( index_t t : m_region )
            if ( t >= m_tr.m_tets.size() || !m_tr.alive( t ) ) return fail( "region must hold live tetrahedra" );
        m_entries.reserve( 4 * ( m_region.size() + m_new_tets.size() ) );
        for ( index_t t : m_region )
        {
            const tetrahedron& tt = m_tr.m_tets[ t ];
            for ( std::size_t i = 0; i < 4; ++i )
            {
                m_region_vertices.push_back( tt.v[ i ] );
                const index_t outer = tt.adj[ i ];
                if ( std::binary_search( in_region.begin(), in_region.end(), outer >> 2 ) ) continue;
                const face_key k = make_face_key( support::inward_face( tt.v, i ) );
                m_entries.push_back( { k.s, k.odd, true, outer } );
            }
        }
        return true;
    }

    bool triangulation::replacement::collect_new_faces()
    {
        for ( std::size_t j = 0; j < m_new_tets.size(); ++j )
        {
            const auto& v = m_new_tets[ j ];
            std::size_t infinite = 4; // 4: none
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t x = v[ i ];
                if ( x == infinite_vertex )
                {
                    if ( infinite != 4 ) return fail( "two infinite vertices" );
                    infinite = i;
                }
                else if ( x >= m_tr.m_store.size() )
                {
                    return fail( "invalid vertex" );
                }
            }
            if ( infinite != 4 )
            {
                // Its orientation follows from the finite tetrahedron at the hull face
                // (check_ghosts()).
                m_ghost_faces.push_back( make_face_key( support::inward_face( v, infinite ) ).s );
            }
            else if ( geometry::orient3d( m_tr.m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != sign::positive )
            {
                return fail( "new tetrahedron " + std::to_string( j ) + " is not positively oriented" );
            }
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const face_key k = make_face_key( support::inward_face( v, i ) );
                m_entries.push_back( { k.s, k.odd, false, static_cast<index_t>( 4 * j + i ) } );
            }
        }
        return true;
    }

    bool triangulation::replacement::pair_faces()
    {
        std::size_t capacity = 16;
        while ( capacity < 2 * m_entries.size() ) capacity *= 2;
        m_table.assign( capacity, -1 );
        m_partner.assign( m_entries.size(), -1 );
        for ( std::size_t k = 0; k < m_entries.size(); ++k )
        {
            const std::size_t i = slot_of( m_entries[ k ].key );
            if ( m_table[ i ] < 0 )
            {
                m_table[ i ] = static_cast<std::int32_t>( k );
                continue;
            }
            const auto first = static_cast<std::size_t>( m_table[ i ] );
            if ( m_partner[ first ] >= 0 ) return fail( "a face is shared by more than two tetrahedra (overlap)" );
            m_partner[ first ] = static_cast<std::int32_t>( k );
            m_partner[ k ] = static_cast<std::int32_t>( first );
        }
        return true;
    }

    bool triangulation::replacement::link_faces()
    {
        m_links.reserve( m_entries.size() / 2 + 1 );
        for ( std::size_t k = 0; k < m_entries.size(); ++k )
        {
            if ( m_partner[ k ] < 0 ) return fail( "the new tetrahedra do not close the region boundary" );
            const auto other = static_cast<std::size_t>( m_partner[ k ] );
            if ( other < k ) continue; // each pair once
            const entry* a = &m_entries[ k ];
            const entry* b = &m_entries[ other ];
            if ( b->boundary ) std::swap( a, b );
            if ( b->boundary ) return fail( "region boundary face appears twice" );
            if ( a->boundary && a->odd != b->odd ) return fail( "boundary face matched wrongly" );
            if ( !a->boundary && a->odd == b->odd ) return fail( "inner face shared wrongly (overlap)" );
            m_links.push_back( { a->boundary, a->ref, b->ref } );
        }
        return true;
    }

    // Every new ghost shares its hull face with a finite tetrahedron.
    bool triangulation::replacement::check_ghosts()
    {
        const auto is_finite = [ & ]( const entry& e )
        {
            return e.boundary ? !m_tr.is_ghost( e.ref >> 2 ) : !contains_infinite( m_new_tets[ e.ref >> 2 ] );
        };
        for ( const auto& g : m_ghost_faces )
        {
            // One of the pair is the ghost itself.
            const auto k = static_cast<std::size_t>( m_table[ slot_of( g ) ] );
            if ( !is_finite( m_entries[ k ] ) && !is_finite( m_entries[ static_cast<std::size_t>( m_partner[ k ] ) ] ) )
                return fail( "a new ghost is not attached to a finite tetrahedron" );
        }
        return true;
    }

    bool triangulation::replacement::check_vertices()
    {
        const auto sort_unique = []( std::vector<index_t>& v )
        {
            std::sort( v.begin(), v.end() );
            v.erase( std::unique( v.begin(), v.end() ), v.end() );
        };
        std::vector<index_t> used;
        for ( const auto& v : m_new_tets ) used.insert( used.end(), v.begin(), v.end() );
        sort_unique( used );
        sort_unique( m_region_vertices );
        if ( m_removed_vertex != invalid_index )
        {
            if ( std::binary_search( used.begin(), used.end(), m_removed_vertex ) )
                return fail( "the removed vertex is still used" );
            m_region_vertices.erase(
                std::remove( m_region_vertices.begin(), m_region_vertices.end(), m_removed_vertex ),
                m_region_vertices.end() );
        }
        if ( !std::includes( used.begin(), used.end(), m_region_vertices.begin(), m_region_vertices.end() ) )
            return fail( "a region vertex would be lost" );
        return true;
    }

    bool triangulation::replacement::allocate_slots( region_context* in_round )
    {
        m_ids.reserve( m_new_tets.size() );
        try
        {
            for ( std::size_t j = 0; j < m_new_tets.size(); ++j ) m_ids.push_back( m_tr.allocate( in_round ) );
        }
        catch ( const capacity_exceeded& )
        {
            for ( index_t id : m_ids ) m_tr.release( id, in_round );
            return false;
        }
        return true;
    }

    result<void> triangulation::replacement::commit( std::vector<index_t>* created, region_context* in_round )
    {
        // May throw, so before any change.
        if ( !allocate_slots( in_round ) )
            return error{ error_code::unsupported_geometry, in_round != nullptr
                                                                ? "replace_tetrahedra: the region's slots are used up"
                                                                : "too many tetrahedra for 32-bit indices" };
        for ( index_t t : m_region ) m_tr.release( t, in_round );
        rewire();
        const auto finite = std::find_if( m_new_tets.begin(), m_new_tets.end(),
                                          []( const std::array<index_t, 4>& v )
                                          {
                                              return !contains_infinite( v );
                                          } );
        if ( finite != m_new_tets.end() )
            ( in_round != nullptr ? in_round->hint : m_tr.m_hint ) =
                m_ids[ static_cast<std::size_t>( finite - m_new_tets.begin() ) ];
        if ( created != nullptr ) *created = std::move( m_ids );
        return {};
    }

    void triangulation::replacement::rewire()
    {
        for ( std::size_t j = 0; j < m_new_tets.size(); ++j )
        {
            m_tr.m_tets[ m_ids[ j ] ].v = m_new_tets[ j ];
            for ( index_t x : m_new_tets[ j ] )
            {
                if ( x == infinite_vertex ) continue;
                if ( x >= m_tr.m_vertex_tet.size() )
                    m_tr.m_vertex_tet.resize( static_cast<std::size_t>( x ) + 1, invalid_index );
                m_tr.m_vertex_tet[ x ] = m_ids[ j ];
            }
        }
        const auto global = [ & ]( index_t enc )
        {
            return 4 * m_ids[ enc >> 2 ] + ( enc & 3u );
        };
        for ( const link& l : m_links )
        {
            const index_t a = global( l.second );
            const index_t b = l.boundary ? l.first : global( l.first );
            m_tr.m_tets[ a >> 2 ].adj[ a & 3u ] = b;
            m_tr.m_tets[ b >> 2 ].adj[ b & 3u ] = a;
        }
        if ( m_removed_vertex != invalid_index )
        {
            // Input points can share a vertex; a removed vertex is never one of them.
            if ( m_removed_vertex < m_tr.m_vertex_tet.size() ) m_tr.m_vertex_tet[ m_removed_vertex ] = invalid_index;
            if ( m_removed_vertex < m_tr.m_vertex_of_point.size() )
                m_tr.m_vertex_of_point[ m_removed_vertex ] = invalid_index;
        }
    }

    result<void> triangulation::insert_by_replacement( index_t p, std::span<const index_t> region,
                                                       std::span<const std::array<index_t, 4>> new_tets,
                                                       std::vector<index_t>* created )
    {
        auto r = replace_tetrahedra( region, new_tets, created );
        if ( !r ) return r.error();
        if ( m_vertex_of_point.size() <= p )
            m_vertex_of_point.resize( static_cast<std::size_t>( p ) + 1, invalid_index );
        m_vertex_of_point[ p ] = p;
        ++m_stats.inserted_points;
        return {};
    }
} // namespace tetramesh::delaunay
