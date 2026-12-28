#include <tetramesh/io.hpp>

#include "tetramesh/io/text.hpp"
#include "tetramesh/support/guard.hpp"

#include <istream>
#include <optional>
#include <string_view>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        [[nodiscard]] result<surface_mesh> parse_off( std::string_view text )
        {
            std::vector<std::pair<std::string_view, std::size_t>> words; // token, line
            for_each_line( text,
                           [ & ]( std::string_view line, std::size_t number )
                           {
                               line = without_comment( line, '#' );
                               for ( auto t : tokens( line ) ) words.push_back( { t, number } );
                               return true;
                           } );
            std::size_t w = 0;
            if ( words.empty() || words[ 0 ].first != "OFF" )
                return std::unexpected( error{ error_code::invalid_input, "OFF: missing \"OFF\"" } );
            ++w;
            auto next_int = [ & ]() -> std::optional<long long>
            {
                if ( w >= words.size() ) return std::nullopt;
                return to_integer( words[ w++ ].first );
            };
            const auto nv = next_int(), nf = next_int(), ne = next_int();
            if ( !nv || !nf || !ne || *nv < 0 || *nf < 0 )
                return std::unexpected( error{ error_code::invalid_input, "OFF: bad counts" } );
            surface_mesh m;
            for ( long long i = 0; i < 3 * *nv; ++i )
            {
                if ( w >= words.size() )
                    return std::unexpected( error{ error_code::invalid_input, "OFF: truncated vertices" } );
                const auto v = to_double( words[ w ].first );
                if ( !v ) return parse_error( "OFF", words[ w ].second, "not a number" );
                m.coordinates.push_back( *v );
                ++w;
            }
            std::vector<index_t> corners;
            for ( long long f = 0; f < *nf; ++f )
            {
                if ( w >= words.size() )
                    return std::unexpected( error{ error_code::invalid_input, "OFF: truncated faces" } );
                const std::size_t line = words[ w ].second;
                const auto n = next_int();
                if ( !n || *n < 3 ) return parse_error( "OFF", line, "a face needs at least three corners" );
                corners.clear();
                for ( long long k = 0; k < *n; ++k )
                {
                    const auto i = next_int();
                    if ( !i || *i < 0 || *i >= *nv ) return parse_error( "OFF", line, "vertex index out of range" );
                    corners.push_back( static_cast<index_t>( *i ) );
                }
                // Skip a color.
                while ( w < words.size() && words[ w ].second == line ) ++w;
                add_polygon( m, corners );
            }
            return m;
        }
    } // namespace

    result<surface_mesh> read_off( std::istream& in )
    {
        return support::guard( "read_off",
                               [ & ]
                               {
                                   return parse_off( read_all( in ) );
                               } );
    }
} // namespace tetramesh::io
