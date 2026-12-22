#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <cstddef>
#include <vector>

namespace tetramesh
{
    /// Vertex, edge and face adjacency of a mesh. In the lists with offsets, the entries
    /// of item i are list[ offsets[ i ] ] to list[ offsets[ i + 1 ] - 1 ], in ascending
    /// order.
    struct mesh_adjacency
    {
        std::vector<std::size_t> vertex_tetrahedra_offsets;
        std::vector<index_t> vertex_tetrahedra;

        /// 2 vertex ids each (smaller first), sorted.
        std::vector<index_t> edges;
        /// 6 per tetrahedron ( a, b, c, d ): ab, ac, ad, bc, bd, cd.
        std::vector<index_t> tetrahedron_edges;
        std::vector<std::size_t> edge_tetrahedra_offsets;
        std::vector<index_t> edge_tetrahedra;

        /// 3 vertex ids each (ascending), sorted.
        std::vector<index_t> faces;
        /// 4 per tetrahedron: face i is opposite vertex i.
        std::vector<index_t> tetrahedron_faces;
        /// 2 per face (smaller first); the second is invalid_index on the boundary.
        std::vector<index_t> face_tetrahedra;
    };

    /// Errors: invalid_input (a vertex id out of range), unsupported_geometry (capacity),
    /// out_of_memory.
    [[nodiscard]] result<mesh_adjacency> build_adjacency( const tet_mesh& mesh );
} // namespace tetramesh
