#include "tetramesh/io/text.hpp"

#include <charconv>
#include <iterator>
#include <system_error>

namespace tetramesh::io
{
    std::unexpected<error> parse_error( std::string_view format, std::size_t line, const std::string& what )
    {
        return std::unexpected( error{ error_code::invalid_input,
                                       std::string( format ) + " line " + std::to_string( line ) + ": " + what } );
    }

    std::unexpected<error> binary_error( std::string_view format, std::size_t offset, const std::string& what )
    {
        return std::unexpected( error{ error_code::invalid_input,
                                       std::string( format ) + " byte " + std::to_string( offset ) + ": " + what } );
    }

    std::string read_all( std::istream& in )
    {
        return std::string( std::istreambuf_iterator<char>( in ), std::istreambuf_iterator<char>() );
    }

    bool is_space( char c )
    {
        return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\f' || c == '\v';
    }

    std::vector<std::string_view> tokens( std::string_view line )
    {
        std::vector<std::string_view> out;
        std::size_t i = 0;
        while ( i < line.size() )
        {
            while ( i < line.size() && is_space( line[ i ] ) ) ++i;
            const std::size_t b = i;
            while ( i < line.size() && !is_space( line[ i ] ) ) ++i;
            if ( i > b ) out.push_back( line.substr( b, i - b ) );
        }
        return out;
    }

    std::optional<double> to_double( std::string_view s )
    {
        if ( !s.empty() && s.front() == '+' ) s.remove_prefix( 1 );
        double v = 0;
        const auto r = std::from_chars( s.data(), s.data() + s.size(), v );
        if ( r.ec != std::errc() || r.ptr != s.data() + s.size() ) return std::nullopt;
        return v;
    }

    std::optional<long long> to_integer( std::string_view s )
    {
        if ( !s.empty() && s.front() == '+' ) s.remove_prefix( 1 );
        long long v = 0;
        const auto r = std::from_chars( s.data(), s.data() + s.size(), v );
        if ( r.ec != std::errc() || r.ptr != s.data() + s.size() ) return std::nullopt;
        return v;
    }

    std::string_view without_comment( std::string_view line, char start )
    {
        return line.substr( 0, line.find( start ) );
    }

    void add_polygon( surface_mesh& m, const std::vector<index_t>& corners )
    {
        for ( std::size_t k = 1; k + 1 < corners.size(); ++k )
        {
            m.triangles.push_back( corners[ 0 ] );
            m.triangles.push_back( corners[ k ] );
            m.triangles.push_back( corners[ k + 1 ] );
        }
        if ( corners.size() > 3 ) ++m.info.triangulated_polygons;
    }
} // namespace tetramesh::io
