#pragma once

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstddef>
#include <istream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace tetramesh::io
{
    [[nodiscard]] std::unexpected<error> parse_error( std::string_view format, std::size_t line,
                                                      const std::string& what );
    [[nodiscard]] std::unexpected<error> binary_error( std::string_view format, std::size_t offset,
                                                       const std::string& what );

    [[nodiscard]] std::string read_all( std::istream& in );

    [[nodiscard]] bool is_space( char c );
    [[nodiscard]] std::vector<std::string_view> tokens( std::string_view line );
    /// The line up to the first `start`.
    [[nodiscard]] std::string_view without_comment( std::string_view line, char start );
    /// Nothing if s is not a number or out of range.
    [[nodiscard]] std::optional<double> to_double( std::string_view s );
    [[nodiscard]] std::optional<long long> to_integer( std::string_view s );

    /// As a fan from the first corner.
    void add_polygon( surface_mesh& m, const std::vector<index_t>& corners );

    /// Calls f( line, number ) until it returns false.
    template <class F>
    void for_each_line( std::string_view text, F&& f )
    {
        std::size_t number = 0;
        std::size_t i = 0;
        while ( i < text.size() )
        {
            std::size_t e = i;
            while ( e < text.size() && text[ e ] != '\n' && text[ e ] != '\r' ) ++e;
            ++number;
            if ( !f( text.substr( i, e - i ), number ) ) return;
            if ( e < text.size() && text[ e ] == '\r' && e + 1 < text.size() && text[ e + 1 ] == '\n' ) ++e;
            i = e + 1;
        }
    }

    /// Calls reader.line( tokens, number ) for every line until it returns an error.
    template <class Reader>
    [[nodiscard]] result<void> read_lines( std::string_view text, Reader& reader,
                                           std::optional<char> comment = std::nullopt )
    {
        result<void> outcome;
        for_each_line( text,
                       [ & ]( std::string_view line, std::size_t number )
                       {
                           if ( comment ) line = without_comment( line, *comment );
                           outcome = reader.line( tokens( line ), number );
                           return outcome.has_value();
                       } );
        return outcome;
    }
} // namespace tetramesh::io
