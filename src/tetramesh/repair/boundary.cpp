#include "tetramesh/repair/boundary.hpp"

#include "tetramesh/arrangement/connected_faces.hpp"
#include "tetramesh/arrangement/winding_number.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <utility>

namespace tetramesh::repair
{
    namespace
    {
        // Finds which triangles are on the boundary of the space enclosed.
        class boundary_finder
        {
        public:
            boundary_finder( const working_surface& s, const std::vector<char>& marked ) : m_surface( s )
            {
                merge_copies( marked );
            }

            enum class side : std::uint8_t
            {
                none,
                behind, ///< the space enclosed is where the normal comes from
                ahead
            };
            struct face
            {
                std::vector<index_t> copies; // triangles with the same vertices
                int net = 0;                 // those with the orientation of the first, less the others
                side enclosed = side::none;
            };

            [[nodiscard]] std::vector<face> run() &&
            {
                const winding_number winding( m_surface.points, m_triangles, m_net );
                const auto parts = connected_faces( m_surface.points, m_triangles,
                                                    [ & ]( index_t a, index_t b )
                                                    {
                                                        return m_net[ a ] == m_net[ b ];
                                                    } );
                for ( const auto& part : parts )
                {
                    const auto beside = winding.beside( part.front() );
                    const bool behind = std::lround( beside.behind ) > 0, ahead = std::lround( beside.ahead ) > 0;
                    const side enclosed = behind == ahead ? side::none : behind ? side::behind : side::ahead;
                    for ( const index_t f : part ) m_faces[ f ].enclosed = enclosed;
                }
                return std::move( m_faces );
            }

        private:
            void merge_copies( const std::vector<char>& marked )
            {
                std::map<triple, face> faces;
                for ( std::size_t t = 0; t < marked.size(); ++t )
                {
                    if ( !marked[ t ] ) continue;
                    const triple& corners = m_surface.triangles[ t ];
                    face& f = faces[ support::sorted( corners ) ];
                    f.copies.push_back( static_cast<index_t>( t ) );
                    const triple& first = m_surface.triangles[ f.copies.front() ];
                    f.net += support::oriented_key( corners ) == support::oriented_key( first ) ? 1 : -1;
                }
                for ( auto& [ key, f ] : faces )
                {
                    m_triangles.push_back( m_surface.triangles[ f.copies.front() ] );
                    m_net.push_back( f.net );
                    m_faces.push_back( std::move( f ) );
                }
            }

            const working_surface& m_surface;
            std::vector<face> m_faces;
            // Per face.
            std::vector<triple> m_triangles;
            std::vector<int> m_net;
        };
    } // namespace

    void keep_boundary( working_surface& s, const std::vector<char>& marked )
    {
        std::vector<char> removed = marked;
        for ( const auto& f : boundary_finder( s, marked ).run() )
        {
            if ( f.enclosed == boundary_finder::side::none ) continue;
            const index_t t = f.copies.front();
            removed[ t ] = 0;
            if ( f.enclosed == boundary_finder::side::ahead ) std::swap( s.triangles[ t ][ 1 ], s.triangles[ t ][ 2 ] );
        }
        s.remove_triangles( removed );
    }
} // namespace tetramesh::repair
