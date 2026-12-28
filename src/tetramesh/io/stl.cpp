#include <tetramesh/io.hpp>

#include "tetramesh/io/binary.hpp"
#include "tetramesh/io/text.hpp"
#include "tetramesh/support/guard.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <istream>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        // Merges corners with equal coordinates.
        class welder
        {
        public:
            explicit welder( surface_mesh& m ) : m_mesh( m ) {}

            index_t add( double x, double y, double z )
            {
                // -0 becomes +0. NaN is equal to nothing and stays.
                const std::array<double, 3> p{ x + 0.0, y + 0.0, z + 0.0 };
                const bool has_nan = std::isnan( x ) || std::isnan( y ) || std::isnan( z );
                if ( !has_nan )
                {
                    const auto it = m_index.find( p );
                    if ( it != m_index.end() )
                    {
                        ++m_mesh.info.merged_vertices;
                        return it->second;
                    }
                }
                const auto id = static_cast<index_t>( m_mesh.coordinates.size() / 3 );
                m_mesh.coordinates.insert( m_mesh.coordinates.end(), { x, y, z } );
                if ( !has_nan ) m_index.emplace( p, id );
                return id;
            }

        private:
            struct key_hash
            {
                std::size_t operator()( const std::array<double, 3>& p ) const noexcept
                {
                    std::uint64_t h = 0xcbf29ce484222325ull;
                    for ( double d : p )
                    {
                        h ^= std::bit_cast<std::uint64_t>( d );
                        h *= 0x100000001b3ull;
                        h ^= h >> 29;
                    }
                    return static_cast<std::size_t>( h );
                }
            };
            surface_mesh& m_mesh;
            std::unordered_map<std::array<double, 3>, index_t, key_hash> m_index;
        };

        // A binary file is little-endian: a header that ends with the number of triangles, then for
        // each triangle a normal, three corners and two more bytes.
        constexpr std::size_t count_position = 80;
        constexpr std::size_t header_size = count_position + sizeof( std::uint32_t );
        constexpr std::size_t vector_size = 3 * sizeof( float );
        constexpr std::size_t triangle_size = 4 * vector_size + 2;

        // The number of triangles; nothing if the file is not binary. Only the size tells: a binary
        // file may start with "solid" too.
        std::optional<std::uint32_t> binary_triangle_count( std::string_view data )
        {
            if ( data.size() < header_size ) return std::nullopt;
            const auto n = load<std::uint32_t>( data.data() + count_position, std::endian::little );
            if ( header_size + std::uint64_t{ triangle_size } * n != data.size() ) return std::nullopt;
            return n;
        }

        [[nodiscard]] surface_mesh parse_stl_binary( std::string_view data, std::uint32_t count )
        {
            surface_mesh m;
            welder w( m );
            m.triangles.reserve( 3 * std::size_t{ count } );
            for ( std::size_t t = 0; t < count; ++t )
            {
                const char* normal = data.data() + header_size + triangle_size * t;
                for ( std::size_t c = 1; c <= 3; ++c )
                {
                    const char* corner = normal + vector_size * c;
                    const auto coordinate = [ corner ]( std::size_t k )
                    {
                        return load<float>( corner + sizeof( float ) * k, std::endian::little );
                    };
                    m.triangles.push_back( w.add( coordinate( 0 ), coordinate( 1 ), coordinate( 2 ) ) );
                }
            }
            return m;
        }

        class stl_ascii_reader
        {
        public:
            // Returns the error that stops the reading, if any.
            [[nodiscard]] result<void> line( const std::vector<std::string_view>& t, std::size_t number )
            {
                if ( t.empty() ) return {};
                if ( t[ 0 ] == "solid" ) ++m_solid;
                if ( t[ 0 ] == "outer" ) m_corners = 0;
                if ( t[ 0 ] == "vertex" ) return vertex( t, number );
                if ( t[ 0 ] == "endloop" ) return end_loop( number );
                return {}; // other statements need no action
            }

            [[nodiscard]] result<surface_mesh> finish()
            {
                if ( m_corners != outside )
                    return std::unexpected( error{ error_code::invalid_input, "STL: unterminated facet" } );
                if ( m_solid > 0 ) m_mesh.surface_ids = std::move( m_ids );
                return std::move( m_mesh );
            }

        private:
            static constexpr int outside = -1; // of a loop

            [[nodiscard]] result<void> vertex( const std::vector<std::string_view>& t, std::size_t number )
            {
                if ( m_corners == outside || m_corners >= 3 || t.size() != 4 )
                    return parse_error( "STL", number, "a facet must have exactly three vertices x y z" );
                std::array<double, 3> xyz{};
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const auto v = to_double( t[ k + 1 ] );
                    if ( !v ) return parse_error( "STL", number, "not a number: " + std::string( t[ k + 1 ] ) );
                    xyz[ k ] = *v;
                }
                m_mesh.triangles.push_back( m_welder.add( xyz[ 0 ], xyz[ 1 ], xyz[ 2 ] ) );
                ++m_corners;
                return {};
            }

            [[nodiscard]] result<void> end_loop( std::size_t number )
            {
                if ( m_corners != 3 ) return parse_error( "STL", number, "a facet must have exactly three vertices" );
                m_corners = outside;
                m_ids.push_back( std::max( m_solid, 0 ) );
                return {};
            }

            surface_mesh m_mesh;
            welder m_welder{ m_mesh };
            std::vector<std::int32_t> m_ids; // per triangle
            std::int32_t m_solid = -1;       // -1: none yet
            int m_corners = outside;
        };

        [[nodiscard]] result<surface_mesh> parse_stl_ascii( std::string_view text )
        {
            stl_ascii_reader reader;
            if ( auto r = read_lines( text, reader ); !r ) return std::unexpected( r.error() );
            return reader.finish();
        }

        [[nodiscard]] result<surface_mesh> parse_stl( std::string_view data )
        {
            if ( const auto count = binary_triangle_count( data ) ) return parse_stl_binary( data, *count );
            std::size_t i = 0;
            while ( i < data.size() && is_space( data[ i ] ) ) ++i;
            if ( data.substr( i, 5 ) == "solid" ) return parse_stl_ascii( data );
            return std::unexpected( error{ error_code::invalid_input,
                                           "STL: neither binary (size != 84 + 50 * count) nor ASCII (no \"solid\")" } );
        }
    } // namespace

    result<surface_mesh> read_stl( std::istream& in )
    {
        return support::guard( "read_stl",
                               [ & ]
                               {
                                   return parse_stl( read_all( in ) );
                               } );
    }
} // namespace tetramesh::io
