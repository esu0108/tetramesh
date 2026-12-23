#pragma once
// The mesh that refinement, optimization and adaptation change: the triangulation, its
// constraints and the space of each tetrahedron.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/editing/vectors.hpp"
#include "tetramesh/sizing/region_borders.hpp"
#include "tetramesh/support/grow.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace tetramesh::editing
{
    using tetrahedron_vertices = std::array<index_t, 4>;

    [[nodiscard]] inline bool has_vertex( const tetrahedron_vertices& v, index_t x )
    {
        return v[ 0 ] == x || v[ 1 ] == x || v[ 2 ] == x || v[ 3 ] == x;
    }
    [[nodiscard]] inline bool is_finite( const tetrahedron_vertices& v )
    {
        return !has_vertex( v, delaunay::infinite_vertex );
    }
    /// The vertex other than a, b and c.
    [[nodiscard]] inline index_t other_vertex( const tetrahedron_vertices& v, index_t a, index_t b, index_t c )
    {
        for ( const index_t x : v )
            if ( x != a && x != b && x != c ) return x;
        return invalid_index;
    }
    /// The vertices other than a and b, in their order.
    [[nodiscard]] inline std::array<index_t, 2> opposite_edge( const tetrahedron_vertices& v, index_t a, index_t b )
    {
        const index_t c = other_vertex( v, a, b, invalid_index );
        return { c, other_vertex( v, a, b, c ) };
    }
    /// v with `from` replaced by `to`.
    [[nodiscard]] inline tetrahedron_vertices replaced( tetrahedron_vertices v, index_t from, index_t to )
    {
        std::replace( v.begin(), v.end(), from, to );
        return v;
    }
    /// Calls f for each edge, in the order 01, 02, 03, 12, 13, 23.
    template <typename F>
    void for_each_edge( const tetrahedron_vertices& v, F&& f )
    {
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j ) f( v[ i ], v[ j ] );
    }

    struct tetrahedron_space
    {
        char meshed = 0; ///< part of the output
        std::int32_t region = 0;
    };

    struct meshed_edge
    {
        std::uint64_t key;   ///< edge_key
        std::int32_t region; ///< of its tetrahedron with the lowest slot
    };

    struct working_mesh
    {
        delaunay::triangulation& tr;
        face_map& faces;
        edge_map& edges;
        // Per tetrahedron slot.
        std::vector<char>& meshed;
        std::vector<std::int32_t>& region;

        void ensure_slots()
        {
            support::grow_to( meshed, tr.slot_count(), char{ 0 } );
            support::grow_to( region, tr.slot_count(), std::int32_t{ 0 } );
        }
        [[nodiscard]] std::vector<sizing::region_border> region_borders() const;
        /// Whether t is a finite tetrahedron that is part of the output.
        [[nodiscard]] bool usable( index_t t ) const
        {
            return t < tr.slot_count() && tr.alive( t ) && !tr.is_ghost( t ) && meshed[ t ];
        }
        [[nodiscard]] tetrahedron_space space( index_t t ) const { return { meshed[ t ], region[ t ] }; }
        void set_space( index_t t, const tetrahedron_space& s )
        {
            meshed[ t ] = s.meshed;
            region[ t ] = s.region;
        }

        /// The coordinates of v, rounded.
        [[nodiscard]] vec position( index_t v ) const { return tr.store().approx( v ); }
        [[nodiscard]] std::array<vec, 4> corners( const tetrahedron_vertices& v ) const
        {
            return { position( v[ 0 ] ), position( v[ 1 ] ), position( v[ 2 ] ), position( v[ 3 ] ) };
        }
        /// Whether the volume is positive in exact arithmetic.
        [[nodiscard]] bool is_positive( const tetrahedron_vertices& v ) const
        {
            return geometry::orient3d( tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == geometry::sign::positive;
        }
        /// v, or v with two vertices exchanged if that is positive.
        [[nodiscard]] tetrahedron_vertices oriented( tetrahedron_vertices v ) const
        {
            if ( geometry::orient3d( tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == geometry::sign::negative )
                std::swap( v[ 0 ], v[ 1 ] );
            return v;
        }
        /// The same with the rounded coordinates of the output, which can invert a flat
        /// tetrahedron.
        [[nodiscard]] bool is_positive_rounded( const tetrahedron_vertices& v ) const
        {
            const auto& s = tr.store();
            return geometry::orient3d( s.approx( v[ 0 ] ), s.approx( v[ 1 ] ), s.approx( v[ 2 ] ),
                                       s.approx( v[ 3 ] ) ) == geometry::sign::positive;
        }

        /// Calls f( tetrahedron, w ) for the tetrahedra around the edge uv, ghosts included, in
        /// the order of the ring: starts with `start`, which must have the edge; w is the
        /// vertex shared with the one before. Stops early, and returns false, if f does.
        template <typename F>
        bool walk_around_edge( index_t start, index_t u, index_t v, F&& f ) const
        {
            index_t t = start;
            index_t behind = opposite_edge( tr.tet( start ).v, u, v )[ 0 ];
            do
            {
                if ( !f( t, behind ) ) return false;
                const auto& tet = tr.tet( t );
                const index_t ahead = other_vertex( tet.v, u, v, behind );
                t = tet.neighbor( support::place_of( tet.v, behind ) );
                behind = ahead;
            } while ( t != start );
            return true;
        }

        /// The tetrahedra around the edge uv, ghosts included; none if it is no edge.
        void edge_star( index_t u, index_t v, std::vector<index_t>& out ) const
        {
            out.clear();
            const index_t start = tr.tetrahedron_at_edge( u, v );
            if ( start == invalid_index ) return;
            walk_around_edge( start, u, v,
                              [ & ]( index_t t, index_t )
                              {
                                  out.push_back( t );
                                  return true;
                              } );
        }
        void finite_edge_star( index_t u, index_t v, std::vector<index_t>& out ) const
        {
            edge_star( u, v, out );
            std::erase_if( out,
                           [ & ]( index_t t )
                           {
                               return tr.is_ghost( t );
                           } );
        }

        /// The edges of the output, each once, sorted by key.
        [[nodiscard]] std::vector<meshed_edge> meshed_edges() const;

        /// Removes unused points. Returns old id -> new id (invalid_index if removed).
        std::vector<index_t> compact();
    };

    /// The parameter of v on the segment; NaN if v is not on it.
    [[nodiscard]] double segment_parameter( const geometry::point_store& store, index_t v,
                                            const input_segment& segment );
} // namespace tetramesh::editing
