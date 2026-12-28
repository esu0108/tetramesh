#include <tetramesh/io.hpp>

#include "tetramesh/support/mesh_keys.hpp"

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/support/guard.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <ios>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        // A region, a surface id or the segments.
        struct entity
        {
            std::int32_t id = 0;
            std::vector<index_t> vertices;
            geometry::bounding_box bounds;
        };

        void write_box( std::ostream& out, const geometry::bounding_box& b )
        {
            out << b.lo[ 0 ] << ' ' << b.lo[ 1 ] << ' ' << b.lo[ 2 ] << ' ' << b.hi[ 0 ] << ' ' << b.hi[ 1 ] << ' '
                << b.hi[ 2 ];
        }

        // By id, in ascending order.
        std::vector<entity> group( const tet_mesh& mesh, std::size_t per, const std::vector<index_t>& vertices,
                                   const std::vector<std::int32_t>& ids, const std::vector<char>& keep )
        {
            std::map<std::int32_t, entity> by_id;
            for ( std::size_t e = 0; e < ids.size(); ++e )
            {
                if ( !keep.empty() && !keep[ e ] ) continue;
                entity& g = by_id[ ids[ e ] ];
                g.id = ids[ e ];
                for ( std::size_t k = 0; k < per; ++k )
                {
                    const index_t v = vertices[ per * e + k ];
                    g.vertices.push_back( v );
                    g.bounds.include( geometry::point_at( mesh.coordinates, v ) );
                }
            }
            std::vector<entity> out;
            for ( auto& [ id, g ] : by_id ) out.push_back( std::move( g ) );
            return out;
        }

        // Each face once, also where it is listed from both sides.
        std::vector<char> first_sides( const tet_mesh& mesh )
        {
            const std::size_t nb = mesh.boundary_triangles.size() / 3;
            std::vector<char> keep( nb, 0 );
            std::set<support::triple> seen;
            for ( std::size_t b = 0; b < nb; ++b )
            {
                const index_t* f = &mesh.boundary_triangles[ 3 * b ];
                keep[ b ] = seen.insert( support::sorted( { f[ 0 ], f[ 1 ], f[ 2 ] } ) ).second ? 1 : 0;
            }
            return keep;
        }

        void write_block( std::ostream& out, int dim, std::size_t tag, int type, std::size_t per,
                          const std::vector<index_t>& vertices, std::size_t& next_element )
        {
            const std::size_t n = vertices.size() / per;
            out << dim << ' ' << tag << ' ' << type << ' ' << n << '\n';
            for ( std::size_t e = 0; e < n; ++e )
            {
                out << next_element++;
                for ( std::size_t k = 0; k < per; ++k ) out << ' ' << vertices[ per * e + k ] + 1;
                out << '\n';
            }
        }
    } // namespace

    void write_msh( const tet_mesh& mesh, std::ostream& out )
    {
        const std::size_t nv = mesh.coordinates.size() / 3;
        const std::vector<entity> volumes = group( mesh, 4, mesh.tetrahedra, mesh.tetrahedron_regions, {} );
        const std::vector<entity> surfaces =
            group( mesh, 3, mesh.boundary_triangles, mesh.boundary_triangle_surface_ids, first_sides( mesh ) );
        entity segments;
        for ( const index_t v : mesh.segment_edges )
        {
            segments.vertices.push_back( v );
            segments.bounds.include( geometry::point_at( mesh.coordinates, v ) );
        }
        const bool has_segments = !segments.vertices.empty();

        const auto flags = out.flags();
        const auto prec = out.precision();
        const auto loc = out.getloc();
        out.imbue( std::locale::classic() );
        out.precision( 17 );

        out << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n";
        out << "$PhysicalNames\n" << volumes.size() + surfaces.size() + ( has_segments ? 1 : 0 ) << '\n';
        if ( has_segments ) out << "1 1 \"segments\"\n";
        for ( std::size_t i = 0; i < surfaces.size(); ++i )
            out << "2 " << i + 1 << " \"surface " << surfaces[ i ].id << "\"\n";
        for ( std::size_t i = 0; i < volumes.size(); ++i )
            out << "3 " << i + 1 << " \"region " << volumes[ i ].id << "\"\n";
        out << "$EndPhysicalNames\n";

        out << "$Entities\n0 " << ( has_segments ? 1 : 0 ) << ' ' << surfaces.size() << ' ' << volumes.size() << '\n';
        if ( has_segments )
        {
            out << "1 ";
            write_box( out, segments.bounds );
            out << " 1 1 0\n";
        }
        for ( std::size_t i = 0; i < surfaces.size(); ++i )
        {
            out << i + 1 << ' ';
            write_box( out, surfaces[ i ].bounds );
            out << " 1 " << i + 1 << " 0\n";
        }
        for ( std::size_t i = 0; i < volumes.size(); ++i )
        {
            out << i + 1 << ' ';
            write_box( out, volumes[ i ].bounds );
            out << " 1 " << i + 1 << " 0\n";
        }
        out << "$EndEntities\n";

        out << "$Nodes\n";
        if ( nv == 0 || volumes.empty() )
        {
            out << "0 0 0 0\n";
        }
        else
        {
            out << "1 " << nv << " 1 " << nv << "\n3 1 0 " << nv << '\n';
            for ( std::size_t v = 0; v < nv; ++v ) out << v + 1 << '\n';
            for ( std::size_t v = 0; v < nv; ++v )
                out << mesh.coordinates[ 3 * v ] << ' ' << mesh.coordinates[ 3 * v + 1 ] << ' '
                    << mesh.coordinates[ 3 * v + 2 ] << '\n';
        }
        out << "$EndNodes\n";

        std::size_t total = segments.vertices.size() / 2;
        for ( const entity& s : surfaces ) total += s.vertices.size() / 3;
        for ( const entity& v : volumes ) total += v.vertices.size() / 4;
        const std::size_t blocks = ( has_segments ? 1 : 0 ) + surfaces.size() + volumes.size();
        out << "$Elements\n" << blocks << ' ' << total << ' ' << ( total > 0 ? 1 : 0 ) << ' ' << total << '\n';
        std::size_t next = 1;
        if ( has_segments ) write_block( out, 1, 1, 1, 2, segments.vertices, next );
        for ( std::size_t i = 0; i < surfaces.size(); ++i )
            write_block( out, 2, i + 1, 2, 3, surfaces[ i ].vertices, next );
        for ( std::size_t i = 0; i < volumes.size(); ++i )
            write_block( out, 3, i + 1, 4, 4, volumes[ i ].vertices, next );
        out << "$EndElements\n";

        out.flags( flags );
        out.precision( prec );
        out.imbue( loc );
    }

    result<void> write_msh( const tet_mesh& mesh, const std::filesystem::path& path )
    {
        std::ofstream f( path, std::ios::binary );
        if ( !f )
            return std::unexpected(
                error{ error_code::invalid_input, "cannot open " + path.string() + " for writing" } );
        if ( auto r = support::guard( "write_msh",
                                      [ & ]() -> result<void>
                                      {
                                          write_msh( mesh, f );
                                          return {};
                                      } );
             !r )
            return r;
        f.flush();
        if ( !f ) return std::unexpected( error{ error_code::invalid_input, "failed to write " + path.string() } );
        return {};
    }
} // namespace tetramesh::io
