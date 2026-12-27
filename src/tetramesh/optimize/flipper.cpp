#include "tetramesh/optimize/flipper.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace tetramesh::optimize
{
    using geometry::sign;

    bool flipper::flip( index_t t )
    {
        return remove_face( t ) || remove_some_edge( t );
    }

    bool flipper::remove_face( index_t t )
    {
        const tetrahedron_vertices v = m_mesh.tr.tet( t ).v;
        const double own_quality = m_measure.quality( v );
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const index_t neighbor = m_mesh.tr.tet( t ).neighbor( i );
            if ( !m_mesh.is_tetrahedron( neighbor ) ) continue;
            const triple f = support::inward_face( v, i );
            if ( m_constraints.is_constraint( f ) || !m_context.owns( neighbor ) ) continue;
            const auto [ a, b, c ] = f;
            const index_t d = v[ i ];
            const index_t e = other_vertex( m_mesh.tr.tet( neighbor ).v, a, b, c );
            const std::array<index_t, 2> old{ t, neighbor };
            // Positive if the segment de crosses the face.
            const std::array<tetrahedron_vertices, 3> tets{ { { b, a, d, e }, { c, b, d, e }, { a, c, d, e } } };
            const double before = std::min( own_quality, m_measure.quality( m_mesh.tr.tet( neighbor ).v ) );
            if ( m_measure.all_better( tets, before ) && m_measure.keeps_limits( old, tets ) &&
                 m_context.replace( old, tets ) )
            {
                ++m_context.counts.face_removals;
                return true;
            }
        }
        return false;
    }

    bool flipper::remove_some_edge( index_t t )
    {
        const tetrahedron_vertices v = m_mesh.tr.tet( t ).v;
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                // Directed: ab and ba can give different results of equal quality.
                const std::uint64_t edge = support::directed_edge_key( v[ i ], v[ j ] );
                if ( m_context.attempts.edge_would_fail( edge ) ) continue;
                if ( m_context.try_once(
                         [ & ]
                         {
                             return remove_edge( t, v[ i ], v[ j ] );
                         },
                         [ & ]
                         {
                             m_context.attempts.edge_failed( edge );
                         } ) )
                    return true;
            }
        return false;
    }

    bool flipper::ring_around( index_t t, index_t a, index_t b, edge_ring& ring )
    {
        if ( m_constraints.has_edge( edge_key( a, b ) ) ) return false;
        ring.tets.clear();
        ring.vertices.clear();
        const bool closed = m_mesh.walk_around_edge( t, a, b,
                                                     [ & ]( index_t next, index_t shared )
                                                     {
                                                         if ( !m_mesh.is_tetrahedron( next ) ||
                                                              !m_context.owns( next ) || ring.tets.size() == max_ring ||
                                                              m_constraints.is_constraint( { a, b, shared } ) )
                                                             return false;
                                                         ring.tets.push_back( next );
                                                         ring.vertices.push_back( shared );
                                                         return true;
                                                     } );
        return closed && ring.tets.size() >= 3;
    }

    // The best triangulation of the ring, by dynamic programming.
    class flipper::ring_triangulation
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
            for ( std::size_t i = 0; i < last; ++i ) quality[ i ][ i + 1 ] = std::numeric_limits<double>::infinity();
            for ( std::size_t length = 2; length <= last; ++length )
                for ( std::size_t i = 0; i + length <= last; ++i )
                {
                    const std::size_t j = i + length;
                    // A part that is not better than before is of no use.
                    quality[ i ][ j ] = before;
                    for ( std::size_t k = i + 1; k < j; ++k )
                    {
                        const double parts = std::min( quality[ i ][ k ], quality[ k ][ j ] );
                        if ( !( parts > quality[ i ][ j ] ) ) continue;
                        const double q = std::min( parts, triangle_quality( i, k, j, side, quality[ i ][ j ] ) );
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

        // Exact only above the cutoff.
        double triangle_quality( std::size_t i, std::size_t j, std::size_t k, sign side, double cutoff )
        {
            const index_t x = m_ring[ i ], y = m_ring[ j ], z = m_ring[ k ];
            const bool positive = side == sign::positive;
            const tetrahedron_vertices with_a =
                positive ? tetrahedron_vertices{ x, y, z, m_a } : tetrahedron_vertices{ y, x, z, m_a };
            const tetrahedron_vertices with_b =
                positive ? tetrahedron_vertices{ y, x, z, m_b } : tetrahedron_vertices{ x, y, z, m_b };
            const double quality_a = m_measure.quality( with_a, cutoff );
            if ( quality_a <= cutoff ) return quality_a;
            const double quality_b = m_measure.quality( with_b, cutoff );
            if ( quality_b <= cutoff ) return quality_b;
            // The sides in exact arithmetic, only now because that takes longer.
            sides& s = m_sides[ i ][ j ][ k ];
            if ( !s.known )
            {
                const geometry::point_store& store = m_mesh.tr.store();
                s.known = true;
                s.a = geometry::orient3d( store, x, y, z, m_a );
                if ( s.a != sign::zero ) s.b = geometry::orient3d( store, x, y, z, m_b );
            }
            if ( s.a != side || s.b != ( positive ? sign::negative : sign::positive ) ) return -1.0;
            return std::min( quality_a, quality_b );
        }

        const working_mesh& m_mesh;
        const quality_measure& m_measure;
        index_t m_a, m_b;
        const std::vector<index_t>& m_ring;
        std::array<std::array<std::array<sides, max_ring>, max_ring>, max_ring> m_sides{};
    };

    bool flipper::remove_edge( index_t t, index_t a, index_t b )
    {
        edge_ring& ring = m_ring;
        if ( !ring_around( t, a, b, ring ) ) return false;
        const double before = m_measure.worst_quality( ring.tets );
        ring_triangulation triangulation( m_mesh, m_measure, a, b, ring.vertices );
        for ( const sign side : { sign::positive, sign::negative } )
        {
            const std::vector<tetrahedron_vertices> tets = triangulation.best( side, before );
            if ( !tets.empty() && m_measure.keeps_limits( ring.tets, tets ) && m_context.replace( ring.tets, tets ) )
            {
                ++m_context.counts.edge_removals;
                return true;
            }
        }
        return false;
    }
} // namespace tetramesh::optimize
