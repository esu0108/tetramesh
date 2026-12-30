#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"
#include "tetramesh/support/flat_hash_map.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    // The steps of replace_by_star(): the first three check, commit() changes.
    class triangulation::star_replacement
    {
    public:
        star_replacement( const triangulation& tr, index_t p, const cavity& c,
                          std::span<const std::array<index_t, 4>> new_tets )
            : m_tr( tr ), m_p( p ), m_cavity( c ), m_new_tets( new_tets ), m_partner( scratch().star_partner )
        {
        }

        [[nodiscard]] bool is_positive() const;
        [[nodiscard]] bool keeps_vertices() const;
        // Whether the boundary is a closed surface: each of its edges has two faces, in
        // opposite directions. The new tetrahedra at these are neighbors.
        [[nodiscard]] bool pair_edges();
        // To the triangulation that was checked. False, with nothing changed, if there are not
        // enough slots.
        [[nodiscard]] bool commit( triangulation& tr, std::vector<index_t>& created, region_context* in_round ) const;

    private:
        // Edge k: from corner k % 3 of boundary face k / 3 to the next.
        [[nodiscard]] index_t corner( std::size_t k, std::size_t further ) const
        {
            return m_cavity.boundary[ k / 3 ].face[ ( k + further ) % 3 ];
        }
        // The face of new tetrahedron j that is opposite its vertex x.
        [[nodiscard]] index_t face_opposite( std::span<const index_t> created, std::size_t j, index_t x ) const
        {
            return encode( created[ j ], support::place_of( m_new_tets[ j ], x ) );
        }

        const triangulation& m_tr;
        index_t m_p;
        const cavity& m_cavity;
        std::span<const std::array<index_t, 4>> m_new_tets;
        std::vector<std::int32_t>& m_partner; ///< per edge: the same one in the other face
    };

    bool triangulation::star_replacement::is_positive() const
    {
        return std::all_of( m_new_tets.begin(), m_new_tets.end(),
                            [ & ]( const std::array<index_t, 4>& v )
                            {
                                return geometry::orient3d( m_tr.m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) ==
                                       sign::positive;
                            } );
    }

    bool triangulation::star_replacement::keeps_vertices() const
    {
        mark_set& on_boundary = scratch().vertices;
        on_boundary.reset();
        for ( const cavity_face& b : m_cavity.boundary )
            for ( index_t x : b.face ) on_boundary.add( x );
        for ( index_t t : m_cavity.tets )
            for ( index_t x : m_tr.m_tets[ t ].v )
                if ( !on_boundary.count( x ) ) return false;
        return true;
    }

    bool triangulation::star_replacement::pair_edges()
    {
        const std::size_t edges = 3 * m_cavity.boundary.size();
        std::size_t capacity = 16;
        while ( capacity < 2 * edges ) capacity *= 2;
        std::vector<std::int32_t>& table = scratch().replace_table; // edges, by open addressing
        table.assign( capacity, -1 );
        m_partner.assign( edges, -1 );
        std::size_t open = 0;
        for ( std::size_t k = 0; k < edges; ++k )
        {
            const std::uint64_t key = support::edge_key( corner( k, 0 ), corner( k, 1 ) );
            const auto differs = [ & ]( std::int32_t other )
            {
                const auto o = static_cast<std::size_t>( other );
                return support::edge_key( corner( o, 0 ), corner( o, 1 ) ) != key;
            };
            std::size_t h = support::mix_hash{}( key ) & ( capacity - 1 );
            while ( table[ h ] >= 0 && differs( table[ h ] ) ) h = ( h + 1 ) & ( capacity - 1 );
            if ( table[ h ] < 0 )
            {
                table[ h ] = static_cast<std::int32_t>( k );
                ++open;
                continue;
            }
            const auto first = static_cast<std::size_t>( table[ h ] );
            if ( m_partner[ first ] >= 0 || corner( first, 0 ) == corner( k, 0 ) ) return false;
            m_partner[ first ] = static_cast<std::int32_t>( k );
            m_partner[ k ] = table[ h ];
            --open;
        }
        return edges > 0 && open == 0;
    }

    bool triangulation::star_replacement::commit( triangulation& tr, std::vector<index_t>& created,
                                                  region_context* in_round ) const
    {
        // Before their slots are used again.
        std::vector<index_t>& outer = scratch().star_outer;
        outer.clear();
        for ( std::size_t j = 0; j < m_new_tets.size(); ++j )
            outer.push_back(
                tr.m_tets[ m_cavity.boundary[ j ].owner ].adj[ support::place_of( m_new_tets[ j ], m_p ) ] );
        created.clear();
        if ( !tr.allocate( m_new_tets.size(), created, in_round ) ) return false;
        for ( index_t t : m_cavity.tets ) tr.release( t, in_round );
        for ( std::size_t j = 0; j < m_new_tets.size(); ++j )
        {
            tr.set_vertices( created[ j ], m_new_tets[ j ] );
            tr.link( face_opposite( created, j, m_p ), outer[ j ] );
            for ( std::size_t k = 3 * j; k < 3 * j + 3; ++k )
            {
                // The faces that join p to the edge, once per pair.
                const auto other = static_cast<std::size_t>( m_partner[ k ] );
                if ( k < other )
                    tr.link( face_opposite( created, j, corner( k, 2 ) ),
                             face_opposite( created, other / 3, corner( other, 2 ) ) );
            }
        }
        return true;
    }

    result<void> triangulation::replace_by_star( index_t p, const cavity& c,
                                                 std::span<const std::array<index_t, 4>> new_tets,
                                                 std::vector<index_t>& created, region_context* in_round )
    {
        const auto invalid = []( const char* message )
        {
            return std::unexpected( error{ error_code::invalid_input, message } );
        };
        star_replacement r( *this, p, c, new_tets );
        if ( !r.is_positive() ) return invalid( "replace_by_star: a new tetrahedron is not positively oriented" );
        if ( !r.keeps_vertices() ) return invalid( "replace_by_star: a vertex would be lost" );
        if ( !r.pair_edges() ) return invalid( "replace_by_star: the boundary is not a closed surface" );
        if ( !r.commit( *this, created, in_round ) ) return out_of_slots( in_round != nullptr );
        return {};
    }

    std::optional<std::vector<std::array<index_t, 4>>> triangulation::joined_to_boundary( index_t p,
                                                                                          const cavity& c ) const
    {
        std::vector<std::array<index_t, 4>> joined;
        joined.reserve( c.boundary.size() );
        for ( const auto& b : c.boundary )
        {
            std::array<index_t, 4> v = m_tets[ b.owner ].v;
            const auto apex = std::ranges::find_if( v,
                                                    [ & ]( index_t x )
                                                    {
                                                        return support::place_of( b.face, x ) == 3;
                                                    } );
            if ( apex == v.end() ) return std::nullopt;
            *apex = p;
            joined.push_back( v );
        }
        return joined;
    }

    bool triangulation::can_commit( index_t p, const cavity& c ) const
    {
        const auto new_tets = joined_to_boundary( p, c );
        if ( !new_tets || c.blocked || c.foreign ) return false;
        star_replacement r( *this, p, c, *new_tets );
        return r.is_positive() && r.keeps_vertices() && r.pair_edges();
    }

    result<std::vector<index_t>> triangulation::commit_cavity( index_t p, const cavity& c, region_context* region )
    {
        if ( c.blocked || c.foreign )
            return std::unexpected( error{ error_code::invalid_input, "commit_cavity: blocked cavity" } );
        const auto new_tets = joined_to_boundary( p, c );
        if ( !new_tets )
            return std::unexpected(
                error{ error_code::invalid_input, "commit_cavity: face is not a face of its owner" } );
        std::vector<index_t> created;
        const bool has_ghosts = std::any_of( c.tets.begin(), c.tets.end(),
                                             [ & ]( index_t t )
                                             {
                                                 return is_ghost( t );
                                             } );
        auto r = has_ghosts ? replace_tetrahedra( c.tets, *new_tets, &created, region )
                            : replace_by_star( p, c, *new_tets, created, region );
        if ( !r ) return std::unexpected( r.error() );
        if ( m_vertex_of_point.size() <= p )
            m_vertex_of_point.resize( static_cast<std::size_t>( p ) + 1, invalid_index );
        m_vertex_of_point[ p ] = p;
        return created;
    }
} // namespace tetramesh::delaunay
