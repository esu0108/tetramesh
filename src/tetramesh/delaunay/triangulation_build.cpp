#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/delaunay/ghost_pairs.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <new>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    namespace
    {
        // A face by its sorted vertices, and where it is (encoded).
        struct face_at
        {
            support::triple key;
            index_t face;
            auto operator<=>( const face_at& ) const = default;
        };
    } // namespace

    void triangulation::link( index_t a, index_t b )
    {
        m_tets[ tet_of( a ) ].adj[ face_of( a ) ] = b;
        m_tets[ tet_of( b ) ].adj[ face_of( b ) ] = a;
    }

    result<std::vector<index_t>> triangulation::add_tetrahedra( std::span<const std::array<index_t, 4>> tets )
    {
        std::vector<face_at> faces;
        faces.reserve( 4 * tets.size() );
        for ( const auto& v : tets )
        {
            const auto t = static_cast<index_t>( m_tets.size() );
            for ( index_t x : v )
                if ( x >= m_store.size() )
                    return std::unexpected(
                        error{ error_code::invalid_input, "from_tetrahedra: vertex id out of range" } );
            if ( geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != sign::positive )
                return std::unexpected(
                    error{ error_code::invalid_input,
                           "from_tetrahedra: tetrahedron " + std::to_string( t ) + " is not positively oriented" } );
            m_tets.push_back( { v, { invalid_index, invalid_index, invalid_index, invalid_index } } );
            for ( std::size_t i = 0; i < 4; ++i )
                faces.push_back( { support::sorted( support::inward_face( v, i ) ), encode( t, i ) } );
            for ( index_t x : v ) m_star_seeds.set( x, t );
        }
        std::sort( faces.begin(), faces.end() );
        std::vector<index_t> boundary;
        for ( std::size_t i = 0; i < faces.size(); )
        {
            std::size_t end = i + 1;
            while ( end < faces.size() && faces[ end ].key == faces[ i ].key ) ++end;
            if ( end - i > 2 )
                return std::unexpected(
                    error{ error_code::invalid_input, "from_tetrahedra: a face of three tetrahedra" } );
            if ( end - i == 2 )
                link( faces[ i ].face, faces[ i + 1 ].face );
            else
                boundary.push_back( faces[ i ].face );
            i = end;
        }
        return boundary;
    }

    result<void> triangulation::close_boundary( std::span<const index_t> boundary )
    {
        const auto ghosts = add_ghosts( boundary );
        if ( !ghosts ) return std::unexpected( ghosts.error() );
        find_other_star_parts( *ghosts );
        return {};
    }

    result<std::vector<index_t>> triangulation::add_ghosts( std::span<const index_t> boundary )
    {
        std::vector<index_t> ghosts;
        ghosts.reserve( boundary.size() );
        std::vector<face_at> faces; // those with the infinite vertex
        faces.reserve( 3 * boundary.size() );
        for ( const index_t face : boundary )
        {
            // Two vertices are swapped to keep the orientation of ghosts.
            const std::size_t i = face_of( face );
            const index_t ghost = allocate();
            tetrahedron g{ m_tets[ tet_of( face ) ].v, { invalid_index, invalid_index, invalid_index, invalid_index } };
            g.v[ i ] = infinite_vertex;
            std::swap( g.v[ ( i + 1 ) % 4 ], g.v[ ( i + 2 ) % 4 ] );
            m_tets[ ghost ] = g;
            ghosts.push_back( ghost );
            link( face, encode( ghost, i ) );
            for ( std::size_t k = 0; k < 4; ++k )
                if ( k != i )
                    faces.push_back( { support::sorted( support::inward_face( g.v, k ) ), encode( ghost, k ) } );
        }
        std::sort( faces.begin(), faces.end() );
        std::vector<ghost_at_edge> around;
        for ( std::size_t i = 0; i < faces.size(); )
        {
            const support::triple& key = faces[ i ].key;
            around.clear();
            for ( ; i < faces.size() && faces[ i ].key == key; ++i )
            {
                const index_t face = faces[ i ].face;
                around.push_back( ghost_seen_from_edge( m_tets[ tet_of( face ) ].v, face_of( face ), face ) );
            }
            if ( !pair_across_gaps( m_store, key[ 0 ], key[ 1 ], around ) )
                return std::unexpected(
                    error{ error_code::invalid_input, "the boundary of the tetrahedra is not closed at an edge" } );
            for ( std::size_t k = 0; k < around.size(); k += 2 ) link( around[ k ].id, around[ k + 1 ].id );
        }
        return ghosts;
    }

    result<void> triangulation::keep_tetrahedra( tet_predicate kept )
    {
        std::vector<char> stays( m_tets.size(), 0 );
        for ( index_t t = 0; t < m_tets.size(); ++t ) stays[ t ] = alive( t ) && !is_ghost( t ) && kept( t ) ? 1 : 0;
        m_star_seeds.clear( m_store.size() );
        std::vector<index_t> boundary;
        for ( index_t t = 0; t < m_tets.size(); ++t )
        {
            if ( !stays[ t ] ) continue;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                m_star_seeds.set( m_tets[ t ].v[ i ], t );
                if ( !stays[ m_tets[ t ].neighbor( i ) ] ) boundary.push_back( encode( t, i ) );
            }
        }
        for ( index_t t = 0; t < stays.size(); ++t )
            if ( !stays[ t ] && alive( t ) ) release( t );
        return close_boundary( boundary );
    }

    std::vector<std::array<index_t, 4>> triangulation::finite_tetrahedra() const
    {
        std::vector<std::array<index_t, 4>> out;
        for ( index_t t = 0; t < m_tets.size(); ++t )
        {
            if ( alive( t ) && !is_ghost( t ) ) out.push_back( m_tets[ t ].v );
        }
        return out;
    }

    result<triangulation> triangulation::from_tetrahedra( geometry::point_store store,
                                                          std::span<const std::array<index_t, 4>> tets )
    {
        try
        {
            const std::size_t n = store.size();
            if ( 5 * tets.size() + 16 >= max_tetrahedra )
                return std::unexpected(
                    error{ error_code::unsupported_geometry, "tetrahedron count exceeds the 32-bit index range" } );
            triangulation tr;
            tr.m_store = std::move( store );
            tr.m_vertex_of_point.resize( n );
            for ( std::size_t v = 0; v < n; ++v ) tr.m_vertex_of_point[ v ] = static_cast<index_t>( v );
            tr.m_star_seeds.clear( n );
            tr.m_tets.reserve( tets.size() * 5 / 4 + 16 );
            const auto boundary = tr.add_tetrahedra( tets );
            if ( !boundary ) return std::unexpected( boundary.error() );
            if ( auto r = tr.close_boundary( *boundary ); !r ) return std::unexpected( r.error() );
            return tr;
        }
        catch ( const std::bad_alloc& )
        {
            return std::unexpected( error{ error_code::out_of_memory, "out of memory building the triangulation" } );
        }
    }
} // namespace tetramesh::delaunay
