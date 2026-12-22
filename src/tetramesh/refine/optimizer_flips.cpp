#include "tetramesh/refine/optimizer_class.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace tetramesh::refine::optimizing
{
    bool optimizer::remove_face( index_t t )
    {
        const tetrahedron_vertices v = m_mesh.tr.tet( t ).v;
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const index_t neighbor = m_mesh.tr.tet( t ).neighbor( i );
            if ( !m_mesh.usable( neighbor ) ) continue;
            const triple f = support::inward_face( v, i );
            if ( m_constraints.is_constraint( f ) || !owned( neighbor ) ) continue;
            const auto [ a, b, c ] = f;
            const index_t d = v[ i ];
            const index_t e = other_vertex( m_mesh.tr.tet( neighbor ).v, a, b, c );
            const std::array<index_t, 2> old{ t, neighbor };
            const std::array<tetrahedron_vertices, 3> tets{ m_mesh.oriented( { a, b, d, e } ),
                                                            m_mesh.oriented( { b, c, d, e } ),
                                                            m_mesh.oriented( { c, a, d, e } ) };
            if ( m_measure.worst_quality( tets ) > m_measure.worst_quality( old ) &&
                 m_measure.keeps_limits( old, tets ) && replace( old, tets ) )
            {
                ++m_stats.face_removals;
                return true;
            }
        }
        return false;
    }

    bool optimizer::remove_some_edge( index_t t )
    {
        const tetrahedron_vertices v = m_mesh.tr.tet( t ).v;
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                // Directed: ab and ba can give different results of equal quality.
                const std::uint64_t edge = support::directed_edge_key( v[ i ], v[ j ] );
                if ( m_attempts.edge_would_fail( edge ) ) continue;
                if ( try_once(
                         [ & ]
                         {
                             return remove_edge( v[ i ], v[ j ] );
                         },
                         [ & ]
                         {
                             m_attempts.edge_failed( edge );
                         } ) )
                    return true;
            }
        return false;
    }

    std::optional<edge_ring> optimizer::ring_around( index_t a, index_t b )
    {
        if ( m_constraints.has_edge( edge_key( a, b ) ) ) return std::nullopt;
        edge_ring ring;
        m_mesh.edge_star( a, b, ring.tets );
        const std::size_t n = ring.tets.size();
        for ( index_t t : ring.tets )
            if ( !m_mesh.usable( t ) || !owned( t ) ) return std::nullopt;
        if ( n < 3 || n > max_ring ) return std::nullopt;
        // Each tetrahedron joins two consecutive ring vertices.
        std::vector<std::array<index_t, 2>> links;
        for ( index_t t : ring.tets )
        {
            links.push_back( opposite_edge( m_mesh.tr.tet( t ).v, a, b ) );
            const auto [ c, d ] = links.back();
            if ( m_constraints.is_constraint( { a, b, c } ) || m_constraints.is_constraint( { a, b, d } ) )
                return std::nullopt;
        }
        ring.vertices = { links[ 0 ][ 0 ], links[ 0 ][ 1 ] };
        links.erase( links.begin() );
        while ( ring.vertices.size() < n )
        {
            const index_t last = ring.vertices.back();
            const auto next = std::find_if( links.begin(), links.end(),
                                            [ & ]( const auto& link )
                                            {
                                                return link[ 0 ] == last || link[ 1 ] == last;
                                            } );
            if ( next == links.end() ) return std::nullopt;
            ring.vertices.push_back( ( *next )[ 0 ] == last ? ( *next )[ 1 ] : ( *next )[ 0 ] );
            links.erase( next );
        }
        return ring;
    }

    namespace
    {
        // The best triangulation of the ring, by dynamic programming.
        class ring_triangulation
        {
        public:
            ring_triangulation( const working_mesh& mesh, const quality_measure& measure, index_t a, index_t b,
                                const std::vector<index_t>& ring )
                : m_mesh( mesh ), m_measure( measure ), m_a( a ), m_b( b ), m_ring( ring )
            {
            }

            // `side`: the side of the triangles that a is on. Empty unless the worst
            // quality is above `before`.
            std::vector<tetrahedron_vertices> best( sign side, double before )
            {
                const std::size_t last = m_ring.size() - 1;
                // Of w[ i .. j ]: the best worst quality, and the apex over ij.
                std::array<std::array<double, max_ring>, max_ring> quality{};
                std::array<std::array<std::size_t, max_ring>, max_ring> apex{};
                for ( std::size_t i = 0; i < last; ++i )
                    quality[ i ][ i + 1 ] = std::numeric_limits<double>::infinity();
                for ( std::size_t length = 2; length <= last; ++length )
                    for ( std::size_t i = 0; i + length <= last; ++i )
                    {
                        const std::size_t j = i + length;
                        quality[ i ][ j ] = -2;
                        for ( std::size_t k = i + 1; k < j; ++k )
                        {
                            const double q =
                                std::min( { quality[ i ][ k ], quality[ k ][ j ], triangle_quality( i, k, j, side ) } );
                            if ( q > quality[ i ][ j ] )
                            {
                                quality[ i ][ j ] = q;
                                apex[ i ][ j ] = k;
                            }
                        }
                    }
                std::vector<tetrahedron_vertices> tets;
                if ( !( quality[ 0 ][ last ] > before ) ) return tets;
                std::vector<std::array<std::size_t, 2>> open{ { 0, last } };
                while ( !open.empty() )
                {
                    const auto [ i, j ] = open.back();
                    open.pop_back();
                    if ( j - i < 2 ) continue;
                    const std::size_t k = apex[ i ][ j ];
                    tets.push_back( m_mesh.oriented( { m_ring[ i ], m_ring[ k ], m_ring[ j ], m_a } ) );
                    tets.push_back( m_mesh.oriented( { m_ring[ i ], m_ring[ k ], m_ring[ j ], m_b } ) );
                    open.push_back( { i, k } );
                    open.push_back( { k, j } );
                }
                return tets;
            }

        private:
            // Computed once, for both calls of best().
            struct sides
            {
                bool known = false;
                sign a = sign::zero;
                sign b = sign::zero;
            };

            double triangle_quality( std::size_t i, std::size_t j, std::size_t k, sign side )
            {
                const index_t x = m_ring[ i ], y = m_ring[ j ], z = m_ring[ k ];
                sides& s = m_sides[ i ][ j ][ k ];
                if ( !s.known )
                {
                    const geometry::point_store& store = m_mesh.tr.store();
                    s.known = true;
                    s.a = geometry::orient3d( store, x, y, z, m_a );
                    if ( s.a != sign::zero ) s.b = geometry::orient3d( store, x, y, z, m_b );
                }
                const bool positive = side == sign::positive;
                if ( s.a != side || s.b != ( positive ? sign::negative : sign::positive ) ) return -1.0;
                const tetrahedron_vertices with_a =
                    positive ? tetrahedron_vertices{ x, y, z, m_a } : tetrahedron_vertices{ y, x, z, m_a };
                const tetrahedron_vertices with_b =
                    positive ? tetrahedron_vertices{ y, x, z, m_b } : tetrahedron_vertices{ x, y, z, m_b };
                return std::min( m_measure.quality( with_a ), m_measure.quality( with_b ) );
            }

            const working_mesh& m_mesh;
            const quality_measure& m_measure;
            index_t m_a, m_b;
            const std::vector<index_t>& m_ring;
            std::array<std::array<std::array<sides, max_ring>, max_ring>, max_ring> m_sides{};
        };
    } // namespace

    bool optimizer::remove_edge( index_t a, index_t b )
    {
        const std::optional<edge_ring> ring = ring_around( a, b );
        if ( !ring ) return false;
        const double before = m_measure.worst_quality( ring->tets );
        ring_triangulation triangulation( m_mesh, m_measure, a, b, ring->vertices );
        for ( const sign side : { sign::positive, sign::negative } )
        {
            const std::vector<tetrahedron_vertices> tets = triangulation.best( side, before );
            if ( !tets.empty() && m_measure.keeps_limits( ring->tets, tets ) && replace( ring->tets, tets ) )
            {
                ++m_stats.edge_removals;
                return true;
            }
        }
        return false;
    }
} // namespace tetramesh::refine::optimizing
