#include <tetramesh/adjacency.hpp>

#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/small_sort.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <tuple>
#include <vector>

namespace tetramesh
{
    namespace
    {
        constexpr std::array<std::array<std::size_t, 2>, 6> local_edges{
            { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 1, 2 }, { 1, 3 }, { 2, 3 } } };

        // A face or an edge of a tetrahedron, by its sorted vertices.
        template <std::size_t N>
        struct incidence
        {
            std::array<index_t, N> v;
            index_t tet;
            std::uint8_t local;

            bool operator<( const incidence& o ) const noexcept
            {
                return std::tie( v, tet, local ) < std::tie( o.v, o.tet, o.local );
            }
        };

        void vertex_lists( const tet_mesh& mesh, std::size_t nv, std::size_t nt, mesh_adjacency& a )
        {
            a.vertex_tetrahedra_offsets.assign( nv + 1, 0 );
            for ( const index_t v : mesh.tetrahedra ) ++a.vertex_tetrahedra_offsets[ std::size_t{ v } + 1 ];
            for ( std::size_t v = 0; v < nv; ++v )
                a.vertex_tetrahedra_offsets[ v + 1 ] += a.vertex_tetrahedra_offsets[ v ];
            a.vertex_tetrahedra.resize( 4 * nt );
            std::vector<std::size_t> fill( a.vertex_tetrahedra_offsets.begin(), a.vertex_tetrahedra_offsets.end() - 1 );
            for ( std::size_t t = 0; t < nt; ++t )
                for ( std::size_t k = 0; k < 4; ++k )
                    a.vertex_tetrahedra[ fill[ mesh.tetrahedra[ 4 * t + k ] ]++ ] = static_cast<index_t>( t );
        }

        bool edge_lists( const tet_mesh& mesh, std::size_t nt, mesh_adjacency& a )
        {
            std::vector<incidence<2>> inc;
            inc.reserve( 6 * nt );
            for ( std::size_t t = 0; t < nt; ++t )
                for ( std::size_t e = 0; e < 6; ++e )
                {
                    index_t x = mesh.tetrahedra[ 4 * t + local_edges[ e ][ 0 ] ];
                    index_t y = mesh.tetrahedra[ 4 * t + local_edges[ e ][ 1 ] ];
                    if ( x > y ) std::swap( x, y );
                    inc.push_back( { { x, y }, static_cast<index_t>( t ), static_cast<std::uint8_t>( e ) } );
                }
            std::sort( inc.begin(), inc.end() );
            a.tetrahedron_edges.assign( 6 * nt, invalid_index );
            a.edge_tetrahedra.reserve( inc.size() );
            for ( std::size_t i = 0; i < inc.size(); ++i )
            {
                if ( i == 0 || inc[ i ].v != inc[ i - 1 ].v )
                {
                    const auto id = checked_index( a.edges.size() / 2 );
                    if ( !id ) return false;
                    a.edges.insert( a.edges.end(), { inc[ i ].v[ 0 ], inc[ i ].v[ 1 ] } );
                    a.edge_tetrahedra_offsets.push_back( i );
                }
                const auto id = static_cast<index_t>( a.edges.size() / 2 - 1 );
                a.tetrahedron_edges[ 6 * std::size_t{ inc[ i ].tet } + inc[ i ].local ] = id;
                a.edge_tetrahedra.push_back( inc[ i ].tet );
            }
            a.edge_tetrahedra_offsets.push_back( inc.size() );
            return true;
        }

        bool face_lists( const tet_mesh& mesh, std::size_t nt, mesh_adjacency& a )
        {
            std::vector<incidence<3>> inc;
            inc.reserve( 4 * nt );
            for ( std::size_t t = 0; t < nt; ++t )
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    support::triple f{};
                    std::size_t k = 0;
                    for ( std::size_t j = 0; j < 4; ++j )
                        if ( j != i ) f[ k++ ] = mesh.tetrahedra[ 4 * t + j ];
                    inc.push_back(
                        { support::sorted( f ), static_cast<index_t>( t ), static_cast<std::uint8_t>( i ) } );
                }
            std::sort( inc.begin(), inc.end() );
            a.tetrahedron_faces.assign( 4 * nt, invalid_index );
            for ( std::size_t i = 0; i < inc.size(); ++i )
            {
                if ( i == 0 || inc[ i ].v != inc[ i - 1 ].v )
                {
                    const auto id = checked_index( a.faces.size() / 3 );
                    if ( !id ) return false;
                    a.faces.insert( a.faces.end(), inc[ i ].v.begin(), inc[ i ].v.end() );
                    a.face_tetrahedra.insert( a.face_tetrahedra.end(), { inc[ i ].tet, invalid_index } );
                }
                else
                {
                    a.face_tetrahedra.back() = inc[ i ].tet; // a valid mesh has at most two
                }
                a.tetrahedron_faces[ 4 * std::size_t{ inc[ i ].tet } + inc[ i ].local ] =
                    static_cast<index_t>( a.faces.size() / 3 - 1 );
            }
            return true;
        }

        [[nodiscard]] result<mesh_adjacency> build( const tet_mesh& mesh )
        {
            const std::size_t nv = mesh.coordinates.size() / 3;
            const std::size_t nt = mesh.tetrahedra.size() / 4;
            for ( const index_t v : mesh.tetrahedra )
                if ( v >= nv )
                    return std::unexpected(
                        error{ error_code::invalid_input, "build_adjacency: tetrahedron vertex out of range" } );
            mesh_adjacency a;
            vertex_lists( mesh, nv, nt, a );
            if ( !edge_lists( mesh, nt, a ) || !face_lists( mesh, nt, a ) )
                return std::unexpected( error{ error_code::unsupported_geometry,
                                               "build_adjacency: more edges or faces than the 32-bit index range" } );
            return a;
        }
    } // namespace

    result<mesh_adjacency> build_adjacency( const tet_mesh& mesh )
    {
        return support::guard( "build_adjacency",
                               [ & ]
                               {
                                   return build( mesh );
                               } );
    }
} // namespace tetramesh
