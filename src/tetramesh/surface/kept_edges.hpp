#pragma once

#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/surface/editable_surface.hpp"

#include <tetramesh/index.hpp>

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::surface
{
    /// The edges that give a surface its shape and its parts: the segments, sharp edges, edges
    /// between surface ids, and edges without exactly two triangles of the same orientation.
    class kept_edges
    {
    public:
        /// An edge is sharp if the cosine of the angle between the normals is below sharp_cosine.
        /// The direction of triangles up to `narrow` wide means nothing: their edges are not sharp.
        kept_edges( const editable_surface& surface, std::span<const std::int32_t> surface_ids, double sharp_cosine,
                    double narrow );

        [[nodiscard]] bool contains( index_t a, index_t b ) const
        {
            return m_edges.contains( support::edge_key( a, b ) );
        }
        /// Whether v is an end of one of them.
        [[nodiscard]] bool has_vertex( index_t v ) const { return m_vertices[ v ] != 0; }

    private:
        void add( index_t a, index_t b );

        support::edge_hash_set m_edges;
        std::vector<char> m_vertices;
    };
} // namespace tetramesh::surface
