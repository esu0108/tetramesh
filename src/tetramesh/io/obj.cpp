#include <tetramesh/io.hpp>

#include "tetramesh/io/text.hpp"
#include "tetramesh/support/guard.hpp"

#include <cstdint>
#include <functional>
#include <istream>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        class obj_reader
        {
        public:
            using tokens_t = std::vector<std::string_view>;

            // Returns the error that stops the reading, if any.
            std::optional<error> line( const tokens_t& t, std::size_t number )
            {
                if ( t.empty() ) return std::nullopt;
                const std::string_view key = t[ 0 ];
                if ( key == "v" ) return vertex( t, number );
                if ( key == "f" ) return face( t, number );
                if ( key == "l" ) return segments( t, number );
                if ( key == "g" || key == "o" ) group( t );
                if ( key == "p" ) ++m_mesh.info.ignored_elements;
                return std::nullopt; // other statements do not affect the surface
            }

            surface_mesh finish()
            {
                if ( m_any_group ) m_mesh.surface_ids = std::move( m_face_group );
                return std::move( m_mesh );
            }

        private:
            [[nodiscard]] long long vertex_count() const
            {
                return static_cast<long long>( m_mesh.coordinates.size() / 3 );
            }

            // Negative references count back from the last vertex.
            [[nodiscard]] std::optional<long long> reference( std::string_view token ) const
            {
                const auto i = to_integer( token.substr( 0, token.find( '/' ) ) );
                if ( !i || *i == 0 ) return std::nullopt;
                return *i > 0 ? *i - 1 : vertex_count() + *i;
            }

            [[nodiscard]] bool in_range( long long idx ) const
            {
                return idx >= 0 && idx < vertex_count() && idx < static_cast<long long>( invalid_index );
            }

            std::optional<error> vertex( const tokens_t& t, std::size_t number )
            {
                if ( t.size() < 4 || t.size() > 5 )
                    return parse_error( "OBJ", number, "a vertex needs x y z (and optionally w)" );
                for ( std::size_t k = 1; k <= 3; ++k )
                {
                    const auto v = to_double( t[ k ] );
                    if ( !v ) return parse_error( "OBJ", number, "not a number: " + std::string( t[ k ] ) );
                    m_mesh.coordinates.push_back( *v );
                }
                if ( t.size() == 5 )
                {
                    const auto w = to_double( t[ 4 ] );
                    if ( !w || *w != 1.0 )
                        return parse_error( "OBJ", number, "homogeneous coordinates with w != 1 are not supported" );
                }
                return std::nullopt;
            }

            std::optional<error> face( const tokens_t& t, std::size_t number )
            {
                if ( t.size() < 4 ) return parse_error( "OBJ", number, "a face needs at least three corners" );
                m_corners.clear();
                for ( std::size_t k = 1; k < t.size(); ++k )
                {
                    const auto idx = reference( t[ k ] );
                    if ( !idx ) return parse_error( "OBJ", number, "bad vertex reference: " + std::string( t[ k ] ) );
                    if ( !in_range( *idx ) )
                        return parse_error( "OBJ", number, "vertex reference out of range: " + std::string( t[ k ] ) );
                    m_corners.push_back( static_cast<index_t>( *idx ) );
                }
                if ( m_current < 0 ) m_current = id_of( "" );
                add_polygon( m_mesh, m_corners );
                m_face_group.resize( m_mesh.triangles.size() / 3, m_current );
                return std::nullopt;
            }

            std::optional<error> segments( const tokens_t& t, std::size_t number )
            {
                if ( t.size() < 3 ) return parse_error( "OBJ", number, "a line needs at least two vertices" );
                index_t previous = invalid_index;
                for ( std::size_t k = 1; k < t.size(); ++k )
                {
                    const auto idx = reference( t[ k ] );
                    if ( !idx || !in_range( *idx ) )
                        return parse_error( "OBJ", number, "bad vertex reference: " + std::string( t[ k ] ) );
                    if ( previous != invalid_index )
                        m_mesh.segments.insert( m_mesh.segments.end(), { previous, static_cast<index_t>( *idx ) } );
                    previous = static_cast<index_t>( *idx );
                }
                return std::nullopt;
            }

            void group( const tokens_t& t )
            {
                std::string name;
                for ( std::size_t k = 1; k < t.size(); ++k )
                {
                    if ( k > 1 ) name += ' ';
                    name += std::string( t[ k ] );
                }
                m_any_group = true;
                m_current = id_of( name );
            }

            std::int32_t id_of( const std::string& name )
            {
                auto it = m_group_ids.find( name );
                if ( it == m_group_ids.end() )
                    it = m_group_ids.emplace( name, static_cast<std::int32_t>( m_group_ids.size() ) ).first;
                return it->second;
            }

            surface_mesh m_mesh;
            std::vector<std::int32_t> m_face_group; // per triangle
            std::map<std::string, std::int32_t, std::less<>> m_group_ids;
            bool m_any_group = false;
            std::int32_t m_current = -1; // -1: no group yet
            std::vector<index_t> m_corners;
        };

        result<surface_mesh> parse_obj( std::string_view text )
        {
            obj_reader reader;
            if ( auto failure = read_lines( text, reader, '#' ) ) return *failure;
            return reader.finish();
        }
    } // namespace

    result<surface_mesh> read_obj( std::istream& in )
    {
        return support::guard_memory( "read_obj",
                                      [ & ]
                                      {
                                          return parse_obj( read_all( in ) );
                                      } );
    }
} // namespace tetramesh::io
