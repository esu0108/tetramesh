#include <tetramesh/io.hpp>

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

        float load_float_le( const unsigned char* p )
        {
            std::uint32_t u = 0;
            for ( int k = 3; k >= 0; --k ) u = ( u << 8 ) | p[ k ];
            return std::bit_cast<float>( u );
        }

        std::uint32_t load_u32_le( const unsigned char* p )
        {
            std::uint32_t u = 0;
            for ( int k = 3; k >= 0; --k ) u = ( u << 8 ) | p[ k ];
            return u;
        }

        [[nodiscard]] result<surface_mesh> parse_stl_binary( std::string_view data )
        {
            surface_mesh m;
            const auto* bytes = reinterpret_cast<const unsigned char*>( data.data() );
            const std::uint32_t n = load_u32_le( bytes + 80 );
            welder w( m );
            m.triangles.reserve( 3 * std::size_t{ n } );
            for ( std::uint32_t t = 0; t < n; ++t )
            {
                const unsigned char* rec = bytes + 84 + 50 * std::size_t{ t };
                for ( std::size_t c = 0; c < 3; ++c )
                {
                    const unsigned char* v = rec + 12 + 12 * c;
                    const double x = load_float_le( v ), y = load_float_le( v + 4 ), z = load_float_le( v + 8 );
                    m.triangles.push_back( w.add( x, y, z ) );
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
            // The size identifies a binary file; it may start with "solid" too.
            if ( data.size() >= 84 )
            {
                const std::uint32_t n = load_u32_le( reinterpret_cast<const unsigned char*>( data.data() ) + 80 );
                if ( 84 + 50 * std::uint64_t{ n } == data.size() ) return parse_stl_binary( data );
            }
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
