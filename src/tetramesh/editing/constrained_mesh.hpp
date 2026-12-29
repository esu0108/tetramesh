#pragma once
// The mesh that refinement, optimization and adaptation change: the triangulation, its
// constraints and the region of each tetrahedron.

#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/editing/vectors.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/sizing/region_borders.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::editing
{
    using support::other_vertex;
    using tetrahedron_vertices = std::array<index_t, 4>;

    [[nodiscard]] inline bool has_vertex( const tetrahedron_vertices& v, index_t x )
    {
        return v[ 0 ] == x || v[ 1 ] == x || v[ 2 ] == x || v[ 3 ] == x;
    }
    [[nodiscard]] inline bool is_finite( const tetrahedron_vertices& v )
    {
        return !has_vertex( v, delaunay::infinite_vertex );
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

    struct edge_of_region
    {
        std::uint64_t key;   ///< edge_key
        std::int32_t region; ///< of its tetrahedron with the lowest slot
    };

    /// Changes to the tetrahedra go through this class, so that each of them has a region. The
    /// constraints are kept by those who make the changes: see constraint_table.
    class constrained_mesh
    {
    public:
        using region_context = delaunay::triangulation::region_context;

        /// regions: per tetrahedron slot; 0 for those beyond its end.
        constrained_mesh( delaunay::triangulation tr, face_map faces, edge_map edges,
                          std::vector<std::int32_t> regions );

        [[nodiscard]] const delaunay::triangulation& tr() const noexcept { return m_tr; }
        [[nodiscard]] const face_map& faces() const noexcept { return m_faces; }
        [[nodiscard]] const edge_map& edges() const noexcept { return m_edges; }
        [[nodiscard]] std::int32_t region_of( index_t t ) const { return m_regions[ t ]; }

        /// Replaces the tetrahedra `old` as triangulation::replace_tetrahedra(). now[ k ] gets the
        /// region of the tetrahedron parents[ k ], one of the old. False, and no change, if the
        /// exact checks refuse it. created: in the order of `now`.
        [[nodiscard]] bool replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> now,
                                    std::span<const index_t> parents, std::vector<index_t>& created,
                                    region_context* in_round = nullptr, index_t removed_vertex = invalid_index );
        /// The same with a new point p. Not for parallel rounds.
        [[nodiscard]] bool insert( index_t p, std::span<const index_t> old, std::span<const tetrahedron_vertices> now,
                                   std::span<const index_t> parents, std::vector<index_t>& created );
        /// Inserts p into its cavity. Returns the new tetrahedra in the order of its boundary, each
        /// with the region of the one that was there. Nothing if the exact checks refuse it.
        [[nodiscard]] std::optional<std::vector<index_t>> insert( index_t p, const delaunay::cavity& cavity,
                                                                  region_context* in_round = nullptr );

        /// To add points, and to move them.
        [[nodiscard]] delaunay::point_editor points( region_context* in_round = nullptr )
        {
            return delaunay::point_editor( m_tr, in_round );
        }

        void set_face( const triple& f, index_t facet ) { m_faces[ f ] = facet; }
        void erase_face( const triple& f ) { m_faces.erase( f ); }
        void set_edge( std::uint64_t k, const input_segment& segment ) { m_edges[ k ] = segment; }
        void erase_edge( std::uint64_t k ) { m_edges.erase( k ); }

        /// As those of the triangulation.
        void begin_round( std::span<region_context> regions, std::span<const std::size_t> tetrahedra,
                          std::span<const std::size_t> points, std::span<const std::size_t> segment_points = {},
                          std::span<const std::size_t> facet_points = {} );
        void end_round( std::span<region_context> regions ) { m_tr.end_round( regions ); }

        [[nodiscard]] std::vector<sizing::region_border> region_borders() const;
        /// Whether t exists and is no ghost.
        [[nodiscard]] bool is_tetrahedron( index_t t ) const
        {
            return t < m_tr.slot_count() && m_tr.alive( t ) && !m_tr.is_ghost( t );
        }

        /// The coordinates of v, rounded.
        [[nodiscard]] vec position( index_t v ) const { return m_tr.store().approx( v ); }
        [[nodiscard]] std::array<vec, 4> corners( const tetrahedron_vertices& v ) const
        {
            return { position( v[ 0 ] ), position( v[ 1 ] ), position( v[ 2 ] ), position( v[ 3 ] ) };
        }
        /// Whether the volume is positive in exact arithmetic.
        [[nodiscard]] bool is_positive( const tetrahedron_vertices& v ) const
        {
            return geometry::orient3d( m_tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == geometry::sign::positive;
        }
        /// v, or v with two vertices exchanged if that is positive.
        [[nodiscard]] tetrahedron_vertices oriented( tetrahedron_vertices v ) const
        {
            if ( geometry::orient3d( m_tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == geometry::sign::negative )
                std::swap( v[ 0 ], v[ 1 ] );
            return v;
        }
        /// The same with the rounded coordinates of the output, which can invert a flat
        /// tetrahedron.
        [[nodiscard]] bool is_positive_rounded( const tetrahedron_vertices& v ) const
        {
            const auto& s = m_tr.store();
            return geometry::orient3d( s.approx( v[ 0 ] ), s.approx( v[ 1 ] ), s.approx( v[ 2 ] ),
                                       s.approx( v[ 3 ] ) ) == geometry::sign::positive;
        }

        /// The tetrahedra around the edge uv, ghosts included; none if it is no edge.
        void edge_star( index_t u, index_t v, std::vector<index_t>& out ) const
        {
            out.clear();
            const index_t start = m_tr.tetrahedron_at_edge( u, v );
            if ( start == invalid_index ) return;
            m_tr.walk_around_edge( start, u, v,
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
                               return m_tr.is_ghost( t );
                           } );
        }

        /// Each edge once, sorted by key.
        [[nodiscard]] std::vector<edge_of_region> all_edges() const;

        /// Removes unused points. Returns old id -> new id (invalid_index if removed).
        std::vector<index_t> compact();

    private:
        [[nodiscard]] std::vector<std::int32_t> regions_of( std::span<const index_t> tetrahedra ) const;
        void set_regions( std::span<const index_t> tetrahedra, std::span<const std::int32_t> regions );

        delaunay::triangulation m_tr;
        face_map m_faces;
        edge_map m_edges;
        std::vector<std::int32_t> m_regions; // per tetrahedron slot
    };

    /// The parameter of v on the segment; NaN if v is not on it.
    [[nodiscard]] double segment_parameter( const geometry::point_store& store, index_t v,
                                            const input_segment& segment );
} // namespace tetramesh::editing
