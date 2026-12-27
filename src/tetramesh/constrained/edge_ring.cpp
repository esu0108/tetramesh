#include "tetramesh/constrained/edge_ring.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/support/polygon_triangulation.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <utility>

namespace tetramesh::constrained
{
    using delaunay::infinite_vertex;
    using geometry::sign;

    namespace
    {
        using tetrahedron_vertices = std::array<index_t, 4>;

        bool is_positive( const geometry::point_store& store, const tetrahedron_vertices& v )
        {
            return geometry::orient3d( store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::positive;
        }

        // The two tetrahedra at a triangle of vertices of the ring.
        class ring_triangle
        {
        public:
            ring_triangle( const edge_ring& ring, std::size_t i, std::size_t k, std::size_t j )
                : m_above{ ring.vertices[ i ], ring.vertices[ k ], ring.vertices[ j ], ring.y },
                  m_below{ ring.vertices[ k ], ring.vertices[ i ], ring.vertices[ j ], ring.x }
            {
            }
            [[nodiscard]] const tetrahedron_vertices& above() const { return m_above; }
            [[nodiscard]] const tetrahedron_vertices& below() const { return m_below; }
            [[nodiscard]] bool is_valid( const geometry::point_store& store ) const
            {
                return is_positive( store, m_above ) && is_positive( store, m_below );
            }

        private:
            tetrahedron_vertices m_above, m_below;
        };

        // Every triangulation has two triangles with two sides of the ring. Most rings have not.
        bool can_be_triangulated( const geometry::point_store& store, const edge_ring& ring )
        {
            const std::size_t n = ring.vertices.size();
            std::size_t ears = 0;
            for ( std::size_t k = 0; k < n && ears < 2; ++k )
                if ( ring_triangle( ring, ( k + n - 1 ) % n, k, ( k + 1 ) % n ).is_valid( store ) ) ++ears;
            return n == 3 || ears == 2;
        }

        // Where the edge was on the hull. False if the hull would not be convex.
        bool close_hull( const geometry::point_store& store, const edge_ring& ring, ring_replacement& r )
        {
            const index_t first = ring.vertices.front(), last = ring.vertices.back();
            const sign bend = geometry::orient3d( store, last, first, ring.x, ring.y );
            if ( bend == sign::negative ) return false;
            if ( bend == sign::positive )
                r.now.push_back( { last, first, ring.x, ring.y } ); // the edge stays on the hull
            else
            {
                r.old.insert( r.old.end(), ring.ghosts.begin(), ring.ghosts.end() );
                r.now.push_back( { last, infinite_vertex, first, ring.y } );
                r.now.push_back( { infinite_vertex, last, first, ring.x } );
            }
            return true;
        }
    } // namespace

    std::optional<edge_ring> ring_around( const delaunay::triangulation& tr, const kept_constraints& kept, index_t t,
                                          index_t x, index_t y )
    {
        if ( kept.has_edge( x, y ) ) return std::nullopt;
        edge_ring ring{ x, y, {}, {}, {} };
        const bool complete = tr.walk_around_edge( t, x, y,
                                                   [ & ]( index_t next, index_t v )
                                                   {
                                                       ring.tetrahedra.push_back( next );
                                                       ring.vertices.push_back( v );
                                                       return !kept.has_face( { x, y, v } );
                                                   } );
        if ( !complete ) return std::nullopt;
        // Tetrahedron i is between the vertices i and i + 1.
        if ( const auto infinite = std::find( ring.vertices.begin(), ring.vertices.end(), infinite_vertex );
             infinite != ring.vertices.end() )
        {
            const auto first = infinite - ring.vertices.begin() + 1;
            std::rotate( ring.vertices.begin(), ring.vertices.begin() + first, ring.vertices.end() );
            std::rotate( ring.tetrahedra.begin(), ring.tetrahedra.begin() + first, ring.tetrahedra.end() );
            ring.vertices.pop_back();
            ring.ghosts.assign( ring.tetrahedra.end() - 2, ring.tetrahedra.end() );
            ring.tetrahedra.resize( ring.tetrahedra.size() - 2 );
        }
        if ( !is_positive( tr.store(), { ring.vertices[ 0 ], ring.vertices[ 1 ], x, y } ) ) std::swap( ring.x, ring.y );
        return ring;
    }

    std::optional<ring_replacement> without_edge( const delaunay::triangulation& tr, const edge_ring& ring,
                                                  support::function_ref<bool( const triple& )> crosses )
    {
        const auto& v = ring.vertices;
        const std::size_t n = v.size();
        if ( n < 3 || !can_be_triangulated( tr.store(), ring ) ) return std::nullopt; // 2: the corner of a hull
        const auto cost = [ & ]( const triple& f ) -> std::size_t
        {
            return crosses( f ) ? 1 : 0;
        };
        // Of the faces at the edge ij, unless it is a side of the ring.
        const auto edge_cost = [ & ]( std::size_t i, std::size_t j ) -> std::size_t
        {
            return j == i + 1 ? 0 : cost( { v[ i ], v[ j ], ring.x } ) + cost( { v[ i ], v[ j ], ring.y } );
        };
        std::size_t old_cost = 0;
        for ( const index_t w : v ) old_cost += cost( { ring.x, ring.y, w } );

        using triangulation_of_ring = support::polygon_triangulation<std::size_t>;
        std::vector<triangulation_of_ring::part> storage( n * n );
        triangulation_of_ring best( storage, n );
        best.run(
            0, old_cost, std::less{},
            [ & ]( std::size_t i, std::size_t k, std::size_t j, std::size_t left, std::size_t right, std::size_t limit )
            {
                std::size_t sum = left + right;
                if ( sum < limit ) sum += edge_cost( i, k ) + edge_cost( k, j );
                if ( sum < limit ) sum += cost( { v[ i ], v[ k ], v[ j ] } );
                return sum < limit && ring_triangle( ring, i, k, j ).is_valid( tr.store() ) ? sum : limit;
            } );
        if ( best.value() + ( ring.ghosts.empty() ? 0 : edge_cost( 0, n - 1 ) ) >= old_cost ) return std::nullopt;

        ring_replacement r{ ring.tetrahedra, {} };
        best.for_each_triangle(
            [ & ]( std::size_t i, std::size_t k, std::size_t j )
            {
                const ring_triangle triangle( ring, i, k, j );
                r.now.push_back( triangle.above() );
                r.now.push_back( triangle.below() );
            } );
        if ( !ring.ghosts.empty() && !close_hull( tr.store(), ring, r ) ) return std::nullopt;
        return r;
    }
} // namespace tetramesh::constrained
