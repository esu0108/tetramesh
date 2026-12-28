#include <tetramesh/io.hpp>

#include "tetramesh/io/text.hpp"
#include "tetramesh/support/guard.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <istream>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        enum class ply_type
        {
            int8,
            uint8,
            int16,
            uint16,
            int32,
            uint32,
            float32,
            float64
        };

        std::optional<ply_type> ply_type_of( std::string_view s )
        {
            if ( s == "char" || s == "int8" ) return ply_type::int8;
            if ( s == "uchar" || s == "uint8" ) return ply_type::uint8;
            if ( s == "short" || s == "int16" ) return ply_type::int16;
            if ( s == "ushort" || s == "uint16" ) return ply_type::uint16;
            if ( s == "int" || s == "int32" ) return ply_type::int32;
            if ( s == "uint" || s == "uint32" ) return ply_type::uint32;
            if ( s == "float" || s == "float32" ) return ply_type::float32;
            if ( s == "double" || s == "float64" ) return ply_type::float64;
            return std::nullopt;
        }

        std::size_t ply_size( ply_type t )
        {
            switch ( t )
            {
            case ply_type::int8:
            case ply_type::uint8:
                return 1;
            case ply_type::int16:
            case ply_type::uint16:
                return 2;
            case ply_type::int32:
            case ply_type::uint32:
            case ply_type::float32:
                return 4;
            case ply_type::float64:
                return 8;
            }
            return 0;
        }

        struct ply_property
        {
            std::string name;
            ply_type type = ply_type::float32;
            bool list = false;
            ply_type count_type = ply_type::uint8;
        };

        struct ply_element
        {
            std::string name;
            std::size_t count = 0;
            std::vector<ply_property> properties;
        };

        class ply_binary_cursor
        {
        public:
            ply_binary_cursor( std::string_view data, std::size_t pos, bool big_endian )
                : m_data( data ), m_pos( pos ), m_big( big_endian )
            {
            }

            std::optional<double> read( ply_type t )
            {
                const std::size_t n = ply_size( t );
                if ( m_pos + n > m_data.size() ) return std::nullopt;
                const bool swap = m_big != ( std::endian::native == std::endian::big );
                unsigned char b[ 8 ] = {};
                for ( std::size_t i = 0; i < n && i < 8; ++i )
                    b[ i ] = static_cast<unsigned char>( m_data[ m_pos + ( swap ? n - 1 - i : i ) ] );
                m_pos += n;
                switch ( t )
                {
                case ply_type::int8:
                {
                    std::int8_t v;
                    std::memcpy( &v, b, 1 );
                    return v;
                }
                case ply_type::uint8:
                    return b[ 0 ];
                case ply_type::int16:
                {
                    std::int16_t v;
                    std::memcpy( &v, b, 2 );
                    return v;
                }
                case ply_type::uint16:
                {
                    std::uint16_t v;
                    std::memcpy( &v, b, 2 );
                    return v;
                }
                case ply_type::int32:
                {
                    std::int32_t v;
                    std::memcpy( &v, b, 4 );
                    return v;
                }
                case ply_type::uint32:
                {
                    std::uint32_t v;
                    std::memcpy( &v, b, 4 );
                    return v;
                }
                case ply_type::float32:
                {
                    float v;
                    std::memcpy( &v, b, 4 );
                    return v;
                }
                case ply_type::float64:
                {
                    double v;
                    std::memcpy( &v, b, 8 );
                    return v;
                }
                }
                return std::nullopt;
            }
            std::size_t position() const { return m_pos; }

        private:
            std::string_view m_data;
            std::size_t m_pos;
            bool m_big;
        };

        bool is_integer_type( ply_type t )
        {
            return t != ply_type::float32 && t != ply_type::float64;
        }

        struct ply_header
        {
            std::vector<ply_element> elements;
            std::string format;
            std::size_t body = 0; ///< position after the header
        };

        [[nodiscard]] result<ply_property> parse_ply_property( const std::vector<std::string_view>& t,
                                                               std::size_t line_number )
        {
            if ( t.size() == 5 && t[ 1 ] == "list" )
            {
                const auto ct = ply_type_of( t[ 2 ] );
                const auto vt = ply_type_of( t[ 3 ] );
                if ( !ct || !vt || !is_integer_type( *ct ) )
                    return parse_error( "PLY", line_number, "bad list property" );
                return ply_property{ std::string( t[ 4 ] ), *vt, true, *ct };
            }
            if ( t.size() == 3 )
            {
                const auto vt = ply_type_of( t[ 1 ] );
                if ( !vt ) return parse_error( "PLY", line_number, "unknown type " + std::string( t[ 1 ] ) );
                return ply_property{ std::string( t[ 2 ] ), *vt, false, ply_type::uint8 };
            }
            return parse_error( "PLY", line_number, "bad property line" );
        }

        [[nodiscard]] result<ply_header> parse_ply_header( std::string_view data )
        {
            ply_header h;
            std::size_t line_number = 0;
            bool magic = false;
            while ( h.body < data.size() )
            {
                std::size_t e = data.find( '\n', h.body );
                if ( e == std::string_view::npos ) e = data.size();
                std::string_view line = data.substr( h.body, e - h.body );
                h.body = e + 1;
                ++line_number;
                const auto t = tokens( line );
                if ( !magic )
                {
                    if ( t.size() != 1 || t[ 0 ] != "ply" ) return parse_error( "PLY", line_number, "missing \"ply\"" );
                    magic = true;
                    continue;
                }
                if ( t.empty() || t[ 0 ] == "comment" || t[ 0 ] == "obj_info" ) continue;
                if ( t[ 0 ] == "format" && t.size() >= 2 )
                {
                    h.format = std::string( t[ 1 ] );
                    continue;
                }
                if ( t[ 0 ] == "element" && t.size() == 3 )
                {
                    const auto n = to_integer( t[ 2 ] );
                    if ( !n || *n < 0 ) return parse_error( "PLY", line_number, "bad element count" );
                    h.elements.push_back( { std::string( t[ 1 ] ), static_cast<std::size_t>( *n ), {} } );
                    continue;
                }
                if ( t[ 0 ] == "property" && !h.elements.empty() )
                {
                    auto p = parse_ply_property( t, line_number );
                    if ( !p ) return std::unexpected( p.error() );
                    h.elements.back().properties.push_back( std::move( p.value() ) );
                    continue;
                }
                if ( t[ 0 ] == "end_header" ) return h;
                return parse_error( "PLY", line_number, "unexpected header line" );
            }
            return std::unexpected( error{ error_code::invalid_input, "PLY: no end_header" } );
        }

        // ASCII tokens or binary values.
        class ply_values
        {
        public:
            ply_values( std::string_view data, std::size_t body, bool ascii, bool big_endian )
                : m_ascii( ascii ), m_cursor( data, std::min( body, data.size() ), big_endian )
            {
                if ( ascii ) m_words = tokens( data.substr( std::min( body, data.size() ) ) );
            }

            std::optional<double> next( ply_type t )
            {
                if ( !m_ascii ) return m_cursor.read( t );
                if ( m_word >= m_words.size() ) return std::nullopt;
                return to_double( m_words[ m_word++ ] );
            }

            std::unexpected<error> fail( const std::string& what ) const
            {
                if ( !m_ascii ) return binary_error( "PLY", m_cursor.position(), what );
                return std::unexpected( error{ error_code::invalid_input, "PLY value " + std::to_string( m_word ) +
                                                                              " after the header: " + what } );
            }

        private:
            bool m_ascii;
            ply_binary_cursor m_cursor;
            std::vector<std::string_view> m_words;
            std::size_t m_word = 0;
        };

        // Positions of the properties that are read; -1 if absent.
        struct ply_layout
        {
            bool vertex = false;
            bool face = false;
            int x = -1, y = -1, z = -1, corners = -1;
        };

        ply_layout layout_of( const ply_element& el )
        {
            ply_layout l;
            l.vertex = el.name == "vertex";
            l.face = el.name == "face";
            for ( std::size_t k = 0; k < el.properties.size(); ++k )
            {
                const auto& p = el.properties[ k ];
                if ( l.vertex && !p.list && p.name == "x" ) l.x = static_cast<int>( k );
                if ( l.vertex && !p.list && p.name == "y" ) l.y = static_cast<int>( k );
                if ( l.vertex && !p.list && p.name == "z" ) l.z = static_cast<int>( k );
                if ( l.face && p.list && ( p.name == "vertex_indices" || p.name == "vertex_index" ) )
                    l.corners = static_cast<int>( k );
            }
            return l;
        }

        // Fills xyz for a vertex, corners for a face.
        [[nodiscard]] result<void> read_ply_row( const ply_element& el, const ply_layout& l, std::size_t vertex_total,
                                                 ply_values& values, double ( &xyz )[ 3 ],
                                                 std::vector<index_t>& corners )
        {
            for ( std::size_t k = 0; k < el.properties.size(); ++k )
            {
                const auto& p = el.properties[ k ];
                const int ki = static_cast<int>( k );
                if ( p.list )
                {
                    const auto n = values.next( p.count_type );
                    if ( !n || *n < 0 || *n != std::floor( *n ) ) return values.fail( "bad list length" );
                    const auto count = static_cast<std::size_t>( *n );
                    for ( std::size_t j = 0; j < count; ++j )
                    {
                        const auto v = values.next( p.type );
                        if ( !v ) return values.fail( "truncated list" );
                        if ( ki != l.corners ) continue;
                        if ( *v < 0 || *v != std::floor( *v ) || *v >= static_cast<double>( vertex_total ) )
                            return values.fail( "vertex index out of range" );
                        corners.push_back( static_cast<index_t>( *v ) );
                    }
                    continue;
                }
                const auto v = values.next( p.type );
                if ( !v ) return values.fail( "truncated element " + el.name );
                if ( ki == l.x ) xyz[ 0 ] = *v;
                if ( ki == l.y ) xyz[ 1 ] = *v;
                if ( ki == l.z ) xyz[ 2 ] = *v;
            }
            return {};
        }

        [[nodiscard]] result<surface_mesh> parse_ply( std::string_view data )
        {
            auto header = parse_ply_header( data );
            if ( !header ) return std::unexpected( header.error() );
            const ply_header& h = header.value();
            const bool ascii = h.format == "ascii";
            const bool big = h.format == "binary_big_endian";
            if ( !ascii && !big && h.format != "binary_little_endian" )
                return std::unexpected( error{ error_code::invalid_input, "PLY: unknown format " + h.format } );

            surface_mesh m;
            std::vector<index_t> corners;
            bool have_vertices = false;
            std::size_t vertex_total = 0;
            ply_values values( data, h.body, ascii, big );
            for ( const auto& el : h.elements )
            {
                const ply_layout l = layout_of( el );
                if ( l.vertex )
                {
                    if ( l.x < 0 || l.y < 0 || l.z < 0 ) return values.fail( "vertex element without x, y and z" );
                    have_vertices = true;
                    vertex_total = el.count;
                }
                if ( l.face )
                {
                    if ( l.corners < 0 ) return values.fail( "face element without vertex_indices" );
                    if ( !have_vertices ) return values.fail( "faces before the vertices are not supported" );
                }
                for ( std::size_t r = 0; r < el.count; ++r )
                {
                    double xyz[ 3 ] = { 0, 0, 0 };
                    corners.clear();
                    if ( auto row = read_ply_row( el, l, vertex_total, values, xyz, corners ); !row )
                        return std::unexpected( row.error() );
                    if ( l.vertex ) m.coordinates.insert( m.coordinates.end(), { xyz[ 0 ], xyz[ 1 ], xyz[ 2 ] } );
                    if ( l.face )
                    {
                        if ( corners.size() < 3 ) return values.fail( "a face needs at least three corners" );
                        add_polygon( m, corners );
                    }
                }
            }
            return m;
        }
    } // namespace

    result<surface_mesh> read_ply( std::istream& in )
    {
        return support::guard( "read_ply",
                               [ & ]
                               {
                                   return parse_ply( read_all( in ) );
                               } );
    }
} // namespace tetramesh::io
