#include <tetramesh/io.hpp>

#include <cctype>
#include <filesystem>
#include <fstream>
#include <string>

namespace tetramesh::io
{
    namespace
    {
        std::string lower_case( std::string s )
        {
            for ( char& c : s ) c = static_cast<char>( std::tolower( static_cast<unsigned char>( c ) ) );
            return s;
        }
    } // namespace

    result<surface_mesh> read_surface( const std::filesystem::path& path )
    {
        std::ifstream in( path, std::ios::binary );
        if ( !in ) return std::unexpected( error{ error_code::invalid_input, "cannot open " + path.string() } );
        const std::string e = lower_case( path.extension().string() );
        if ( e == ".obj" ) return read_obj( in );
        if ( e == ".stl" ) return read_stl( in );
        if ( e == ".ply" ) return read_ply( in );
        if ( e == ".off" ) return read_off( in );
        return std::unexpected(
            error{ error_code::invalid_input, "unknown surface file extension: " + path.extension().string() } );
    }
} // namespace tetramesh::io
