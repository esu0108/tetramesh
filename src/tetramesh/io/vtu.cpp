#include <tetramesh/io.hpp>

#include "tetramesh/support/guard.hpp"

#include <fstream>
#include <ios>
#include <locale>

namespace tetramesh::io
{
    void write_vtu( const tet_mesh& mesh, std::ostream& out )
    {
        const std::size_t nv = mesh.coordinates.size() / 3;
        const std::size_t nt = mesh.tetrahedra.size() / 4;
        const auto flags = out.flags();
        const auto prec = out.precision();
        const auto loc = out.getloc();
        out.imbue( std::locale::classic() ); // '.' as decimal separator
        out.precision( 17 );
        out << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <UnstructuredGrid>\n"
            << "    <Piece NumberOfPoints=\"" << nv << "\" NumberOfCells=\"" << nt << "\">\n"
            << "      <Points>\n        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for ( std::size_t i = 0; i < nv; ++i )
        {
            out << "          " << mesh.coordinates[ 3 * i ] << ' ' << mesh.coordinates[ 3 * i + 1 ] << ' '
                << mesh.coordinates[ 3 * i + 2 ] << '\n';
        }
        out << "        </DataArray>\n      </Points>\n"
            << "      <PointData Scalars=\"steiner\">\n"
            << "        <DataArray type=\"UInt8\" Name=\"steiner\" format=\"ascii\">\n";
        for ( std::size_t i = 0; i < nv; ++i ) out << ( i >= mesh.input_vertex_count ? "1\n" : "0\n" );
        out << "        </DataArray>\n      </PointData>\n"
            << "      <CellData Scalars=\"region\">\n"
            << "        <DataArray type=\"Int32\" Name=\"region\" format=\"ascii\">\n";
        for ( std::size_t t = 0; t < nt; ++t ) out << mesh.tetrahedron_regions[ t ] << '\n';
        out << "        </DataArray>\n      </CellData>\n"
            << "      <Cells>\n        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
        for ( std::size_t t = 0; t < nt; ++t )
        {
            out << "          " << mesh.tetrahedra[ 4 * t ] << ' ' << mesh.tetrahedra[ 4 * t + 1 ] << ' '
                << mesh.tetrahedra[ 4 * t + 2 ] << ' ' << mesh.tetrahedra[ 4 * t + 3 ] << '\n';
        }
        out << "        </DataArray>\n        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
        for ( std::size_t t = 0; t < nt; ++t ) out << 4 * ( t + 1 ) << '\n';
        out << "        </DataArray>\n        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for ( std::size_t t = 0; t < nt; ++t ) out << "10\n"; // VTK_TETRA
        out << "        </DataArray>\n      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
        out.flags( flags );
        out.precision( prec );
        out.imbue( loc );
    }

    result<void> write_vtu( const tet_mesh& mesh, const std::filesystem::path& path )
    {
        std::ofstream f( path, std::ios::binary );
        if ( !f )
            return std::unexpected(
                error{ error_code::invalid_input, "cannot open " + path.string() + " for writing" } );
        if ( auto r = support::guard( "write_vtu",
                                      [ & ]() -> result<void>
                                      {
                                          write_vtu( mesh, f );
                                          return {};
                                      } );
             !r )
            return r;
        f.flush();
        if ( !f ) return std::unexpected( error{ error_code::invalid_input, "failed to write " + path.string() } );
        return {};
    }
} // namespace tetramesh::io
