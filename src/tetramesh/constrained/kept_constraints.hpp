#pragma once
// The edges and faces that a triangulation must keep.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/mesh_maps.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <span>

namespace tetramesh::constrained
{
    using support::triple;

    class kept_constraints
    {
    public:
        void add_edge( index_t a, index_t b ) { m_edges.insert( support::edge_key( a, b ) ); }
        void add_face( const triple& f ) { m_faces.insert( support::sorted( f ) ); }
        [[nodiscard]] bool has_edge( index_t a, index_t b ) const
        {
            return m_edges.contains( support::edge_key( a, b ) );
        }
        [[nodiscard]] bool has_face( const triple& f ) const { return m_faces.contains( support::sorted( f ) ); }

        /// Whether one of them is in the region, but not in the tetrahedra that replace it.
        [[nodiscard]] bool would_lose_any( const delaunay::triangulation& tr, std::span<const index_t> region,
                                           std::span<const std::array<index_t, 4>> now ) const;

    private:
        support::edge_hash_set m_edges;
        support::face_hash_set m_faces;
    };
} // namespace tetramesh::constrained
