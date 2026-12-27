#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include "tetramesh/geometry/location.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/projection.hpp"

#include <algorithm>
#include <optional>
#include <functional>
#include <cstdint>
#include <atomic>
#include <string>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        support::triple face_key( const tetrahedron& t, std::size_t i )
        {
            return support::sorted( support::inward_face( t.v, i ) );
        }

        check_result fail( check_result r, std::string msg )
        {
            r.ok = false;
            r.message = std::move( msg );
            return r;
        }

        struct tet_chunk
        {
            std::string failure; ///< empty: none
            std::size_t finite = 0, ghosts = 0;
            std::vector<support::triple> faces;
        };

        // Each check returns what is wrong with tetrahedron t, or nullptr.
        class tetrahedron_checker
        {
        public:
            tetrahedron_checker( const triangulation& tr, check_level level ) : m_tr( tr ), m_level( level ) {}

            [[nodiscard]] const char* check( index_t t ) const
            {
                if ( const char* problem = check_vertices( t ) ) return problem;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    if ( const char* problem = check_neighbor( t, i ) ) return problem;
                    if ( m_level < check_level::structure ) continue;
                    if ( const char* problem = check_delaunay( t, i ) ) return problem;
                }
                return nullptr;
            }

        private:
            [[nodiscard]] const char* check_vertices( index_t t ) const
            {
                const std::array<index_t, 4>& v = m_tr.tet( t ).v;
                for ( index_t x : v )
                    if ( x != infinite_vertex && x >= m_tr.store().size() ) return " has an invalid vertex id";
                if ( std::count( v.begin(), v.end(), infinite_vertex ) > 1 )
                    return " has more than one infinite vertex";
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j )
                        if ( v[ i ] == v[ j ] ) return " has a repeated vertex";
                if ( !m_tr.is_ghost( t ) &&
                     geometry::orient3d( m_tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != geometry::sign::positive )
                    return " is not positively oriented (flat or inverted)";
                return nullptr;
            }

            [[nodiscard]] const char* check_neighbor( index_t t, std::size_t i ) const
            {
                const tetrahedron& tet = m_tr.tet( t );
                const index_t n = tet.neighbor( i );
                const std::size_t j = tet.neighbor_face( i );
                if ( n >= m_tr.slot_count() || !m_tr.alive( n ) ) return " has a dead or invalid neighbor";
                const tetrahedron& other = m_tr.tet( n );
                if ( other.neighbor( j ) != t || other.neighbor_face( j ) != i ) return " adjacency is not symmetric";
                if ( face_key( tet, i ) != face_key( other, j ) ) return " shares a face with mismatching vertices";
                if ( other.v[ j ] == tet.v[ i ] ) return " is duplicated by its neighbor";
                return nullptr;
            }

            [[nodiscard]] const char* check_delaunay( index_t t, std::size_t i ) const
            {
                const tetrahedron& tet = m_tr.tet( t );
                const index_t n = tet.neighbor( i );
                const index_t opposite = m_tr.tet( n ).v[ tet.neighbor_face( i ) ];
                const bool only_structure = m_level == check_level::structure;
                if ( !m_tr.is_ghost( t ) )
                {
                    if ( opposite != infinite_vertex )
                        return !only_structure && m_tr.in_conflict( t, opposite ) ? " is not locally Delaunay"
                                                                                  : nullptr;
                    // Its own opposite vertex must be inside the hull.
                    return m_tr.in_conflict( n, tet.v[ i ] ) ? " lies beyond its own hull face" : nullptr;
                }
                if ( opposite == infinite_vertex || !m_tr.is_ghost( n ) ) return nullptr;
                // Two hull faces: locally convex, and Delaunay if coplanar.
                std::array<index_t, 4> v = tet.v;
                std::replace( v.begin(), v.end(), infinite_vertex, opposite );
                const auto o = geometry::orient3d( m_tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] );
                const bool convex =
                    o == geometry::sign::negative ||
                    ( o == geometry::sign::zero && ( only_structure || !m_tr.in_conflict( t, opposite ) ) );
                return convex ? nullptr : " hull is not locally convex";
            }

            const triangulation& m_tr;
            check_level m_level;
        };

        // Stops at the first failure.
        tet_chunk check_tetrahedra( const triangulation& tr, check_level level, std::vector<std::uint8_t>& is_vertex,
                                    std::size_t begin, std::size_t end )
        {
            const tetrahedron_checker checker( tr, level );
            tet_chunk c;
            for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
            {
                if ( !tr.alive( t ) ) continue;
                if ( const char* problem = checker.check( t ) )
                {
                    c.failure = "tetrahedron " + std::to_string( t ) + problem;
                    return c;
                }
                if ( tr.is_ghost( t ) )
                {
                    ++c.ghosts;
                    continue;
                }
                ++c.finite;
                if ( level == check_level::neighbors ) continue;
                const tetrahedron& tet = tr.tet( t );
                for ( index_t v : tet.v )
                    std::atomic_ref<std::uint8_t>( is_vertex[ v ] ).store( 1, std::memory_order_relaxed );
                // Each shared face once.
                for ( std::size_t i = 0; i < 4; ++i )
                    if ( t < tet.neighbor( i ) || tr.is_ghost( tet.neighbor( i ) ) )
                        c.faces.push_back( face_key( tet, i ) );
            }
            return c;
        }

        struct edge_chunk
        {
            std::vector<std::array<index_t, 2>> edges;
            bool open_ring = false;
        };

        // Each edge once: from the tetrahedron with the smallest id around it.
        edge_chunk ring_edges( const triangulation& tr, std::size_t b, std::size_t e )
        {
            edge_chunk c;
            for ( auto t = static_cast<index_t>( b ); t < e && !c.open_ring; ++t )
            {
                if ( !tr.alive( t ) || tr.is_ghost( t ) ) continue;
                const auto& v = tr.tet( t ).v;
                for ( std::size_t i = 0; i < 4 && !c.open_ring; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j )
                    {
                        const index_t a = v[ i ], bb = v[ j ];
                        // Walk around the edge ( a, bb ), leaving w behind.
                        index_t w = invalid_index;
                        for ( index_t x : v )
                            if ( x != a && x != bb )
                            {
                                w = x;
                                break;
                            }
                        index_t cur = t;
                        bool owner = true;
                        constexpr int max_steps = 1 << 16;
                        int steps = 0;
                        do
                        {
                            const tetrahedron& ct = tr.tet( cur );
                            const index_t next = ct.neighbor( support::place_of( ct.v, w ) );
                            index_t x = invalid_index;
                            for ( index_t y : ct.v )
                                if ( y != a && y != bb && y != w ) x = y;
                            w = x;
                            cur = next;
                            if ( cur < t && !tr.is_ghost( cur ) )
                            {
                                owner = false;
                                break;
                            }
                        } while ( cur != t && ++steps < max_steps );
                        if ( owner && cur != t )
                        {
                            c.open_ring = true;
                            break;
                        }
                        if ( owner ) c.edges.push_back( { std::min( a, bb ), std::max( a, bb ) } );
                    }
            }
            return c;
        }

        // A vertex whose star is not all of its tetrahedra and ghosts. Only the star of a hull vertex
        // can have several parts.
        std::optional<index_t> vertex_with_incomplete_star( const triangulation& tr, unsigned threads )
        {
            std::vector<std::size_t> expected( tr.store().size(), 0 );
            std::vector<char> on_hull( expected.size(), 0 );
            for ( index_t t = 0; t < tr.slot_count(); ++t )
            {
                if ( !tr.alive( t ) ) continue;
                const bool ghost = tr.is_ghost( t );
                for ( const index_t v : tr.tet( t ).v )
                {
                    if ( v == infinite_vertex ) continue;
                    ++expected[ v ];
                    if ( ghost ) on_hull[ v ] = 1;
                }
            }
            const auto wrong = support::map_chunks<std::optional<index_t>>(
                expected.size(), 1024, threads,
                [ & ]( std::size_t begin, std::size_t end )
                {
                    std::vector<index_t> star;
                    for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                    {
                        if ( !on_hull[ v ] ) continue;
                        tr.star_with_ghosts( v, star );
                        if ( star.size() != expected[ v ] ) return std::optional<index_t>( v );
                    }
                    return std::optional<index_t>();
                } );
            for ( const auto& v : wrong )
                if ( v ) return v;
            return std::nullopt;
        }

        // Every point is a vertex or a duplicate of one.
        std::optional<std::string> check_point_map( const triangulation& tr, check_level level,
                                                    const std::vector<std::uint8_t>& is_vertex )
        {
            const auto& store = tr.store();
            const std::size_t n = store.size();
            const auto vop = tr.vertex_of_point();
            for ( std::size_t p = 0; p < n; ++p )
            {
                const index_t v = vop[ p ];
                if ( level == check_level::domain && !is_vertex[ p ] ) continue;
                if ( v == invalid_index || v >= n ) return "point " + std::to_string( p ) + " has no vertex";
                if ( v == p )
                {
                    if ( !is_vertex[ p ] )
                        return "point " + std::to_string( p ) + " is not a vertex of any tetrahedron";
                    const index_t it = tr.incident_tetrahedron( static_cast<index_t>( p ) );
                    const bool ok_incident = it != invalid_index && it < tr.slot_count() && tr.alive( it ) &&
                                             std::find( tr.tet( it ).v.begin(), tr.tet( it ).v.end(),
                                                        static_cast<index_t>( p ) ) != tr.tet( it ).v.end();
                    if ( !ok_incident ) return "vertex " + std::to_string( p ) + " has a stale incident tetrahedron";
                }
                else
                {
                    if ( vop[ v ] != v || !geometry::same_point( store, v, static_cast<index_t>( p ) ) )
                        return "duplicate point " + std::to_string( p ) + " maps to a wrong vertex";
                    if ( is_vertex[ p ] ) return "duplicate point " + std::to_string( p ) + " is also a vertex";
                }
            }
            return std::nullopt;
        }

        // For small inputs only.
        std::optional<std::string> check_global( const triangulation& tr )
        {
            const auto& store = tr.store();
            const std::size_t n = store.size();
            const auto vop = tr.vertex_of_point();
            const auto tets = tr.finite_tetrahedra();
            for ( index_t t = 0; t < tr.slot_count(); ++t )
            {
                if ( !tr.alive( t ) || tr.is_ghost( t ) ) continue;
                const auto& v = tr.tet( t ).v;
                for ( std::size_t p = 0; p < n; ++p )
                {
                    if ( vop[ p ] != p || p == v[ 0 ] || p == v[ 1 ] || p == v[ 2 ] || p == v[ 3 ] ) continue;
                    if ( tr.in_conflict( t, static_cast<index_t>( p ) ) )
                        return "tetrahedron " + std::to_string( t ) + " circumsphere contains point " +
                               std::to_string( p );
                }
            }
            // Only tetrahedra with exact coordinates.
            const auto& pts = store;
            auto P = [ & ]( index_t v ) -> const geometry::point3d&
            {
                return pts.approx( v );
            };
            std::vector<std::array<index_t, 4>> explicit_tets;
            for ( const auto& t : tets )
            {
                if ( store.is_explicit( t[ 0 ] ) && store.is_explicit( t[ 1 ] ) && store.is_explicit( t[ 2 ] ) &&
                     store.is_explicit( t[ 3 ] ) )
                    explicit_tets.push_back( t );
            }
            for ( const auto& t : explicit_tets )
            {
                geometry::point3d c{};
                for ( std::size_t k = 0; k < 3; ++k )
                    c[ k ] = ( P( t[ 0 ] )[ k ] + P( t[ 1 ] )[ k ] + P( t[ 2 ] )[ k ] + P( t[ 3 ] )[ k ] ) / 4;
                if ( !geometry::locate_in_tetrahedron( c, P( t[ 0 ] ), P( t[ 1 ] ), P( t[ 2 ] ), P( t[ 3 ] ) )
                          .strictly_inside( 4 ) )
                    continue; // a very flat tetrahedron
                int containing = 0;
                for ( const auto& q : explicit_tets )
                {
                    if ( geometry::locate_in_tetrahedron( c, P( q[ 0 ] ), P( q[ 1 ] ), P( q[ 2 ] ), P( q[ 3 ] ) )
                             .strictly_inside( 4 ) )
                        ++containing;
                }
                if ( containing != 1 )
                    return "tetrahedra overlap (a centroid lies inside " + std::to_string( containing ) +
                           " tetrahedra)";
            }
            return std::nullopt;
        }

        // The number of different edges or faces, each with its smallest vertex first. Empties
        // the parts.
        template <typename T, typename Part>
        std::size_t count_different( std::vector<Part>& parts, std::vector<T> Part::*list, std::size_t vertices,
                                     unsigned threads )
        {
            std::size_t total = 0;
            for ( const Part& part : parts ) total += ( part.*list ).size();
            std::vector<T> all;
            all.reserve( total );
            for ( Part& part : parts )
            {
                all.insert( all.end(), ( part.*list ).begin(), ( part.*list ).end() );
                std::vector<T>().swap( part.*list );
            }
            support::bucket_sort(
                all, vertices,
                []( const T& x )
                {
                    return std::size_t{ x[ 0 ] };
                },
                std::less<>{}, threads );
            return static_cast<std::size_t>( std::unique( all.begin(), all.end() ) - all.begin() );
        }
    } // namespace

    check_result check_triangulation( const triangulation& tr, check_level level, unsigned threads )
    {
        check_result r;
        std::vector<std::uint8_t> is_vertex( tr.store().size(), 0 );
        // The failure of the lowest tetrahedron is reported.
        auto parts = support::map_chunks<tet_chunk>( tr.slot_count(), 4096, threads,
                                                     [ & ]( std::size_t begin, std::size_t end )
                                                     {
                                                         return check_tetrahedra( tr, level, is_vertex, begin, end );
                                                     } );
        for ( const tet_chunk& part : parts )
        {
            if ( !part.failure.empty() ) return fail( r, part.failure );
            r.finite_tetrahedra += part.finite;
            r.ghost_tetrahedra += part.ghosts;
        }
        if ( r.finite_tetrahedra == 0 ) return fail( r, "no finite tetrahedra" );
        if ( level == check_level::neighbors ) return r;
        auto edge_parts = support::map_chunks<edge_chunk>( tr.slot_count(), 4096, threads,
                                                           [ & ]( std::size_t begin, std::size_t end )
                                                           {
                                                               return ring_edges( tr, begin, end );
                                                           } );
        for ( const edge_chunk& part : edge_parts )
            if ( part.open_ring ) return fail( r, "the tetrahedra around an edge do not form a closed ring" );

        std::size_t rings = 0;
        for ( const edge_chunk& part : edge_parts ) rings += part.edges.size();

        r.vertices = static_cast<std::size_t>( std::count( is_vertex.begin(), is_vertex.end(), std::uint8_t{ 1 } ) );
        const std::size_t faces = count_different( parts, &tet_chunk::faces, is_vertex.size(), threads );
        const std::size_t edges = count_different( edge_parts, &edge_chunk::edges, is_vertex.size(), threads );
        if ( rings != edges ) return fail( r, "the tetrahedra around an edge form more than one ring" );
        const long long euler =
            static_cast<long long>( r.vertices + faces ) - static_cast<long long>( edges + r.finite_tetrahedra );
        if ( euler != 1 && level >= check_level::structure )
            return fail( r, "Euler characteristic is " + std::to_string( euler ) + " (expected 1 for a ball)" );
        if ( auto problem = check_point_map( tr, level, is_vertex ) ) return fail( r, *problem );
        if ( const auto v = vertex_with_incomplete_star( tr, threads ) )
            return fail( r, "tetrahedra at vertex " + std::to_string( *v ) + " are not found" );
        if ( level == check_level::global )
            if ( auto problem = check_global( tr ) ) return fail( r, *problem );
        return r;
    }
} // namespace tetramesh::delaunay
