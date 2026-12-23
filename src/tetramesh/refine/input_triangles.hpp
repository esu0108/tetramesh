#pragma once

#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace tetramesh::refine
{
    /// The triangles of the input and their edges.
    class input_triangles
    {
    public:
        /// Vertex a of a triangle, with the edges ab and ac.
        struct corner
        {
            index_t a, b, c;
            vec ab, ac;
        };

        /// inner_edges: the edges inside of a facet of several triangles.
        input_triangles( const working_mesh& mesh, std::span<const index_t> triangles,
                         std::unordered_set<std::uint64_t> inner_edges )
            : m_mesh( mesh ), m_vertices( triangles ), m_inner_edges( std::move( inner_edges ) )
        {
        }

        /// 3 vertices per triangle.
        [[nodiscard]] std::span<const index_t> vertices() const { return m_vertices; }
        [[nodiscard]] bool has_inner_edges() const { return !m_inner_edges.empty(); }
        [[nodiscard]] bool is_inner( index_t a, index_t b ) const
        {
            return m_inner_edges.count( edge_key( a, b ) ) != 0;
        }
        [[nodiscard]] vec edge( index_t a, index_t b ) const
        {
            return sub( m_mesh.position( b ), m_mesh.position( a ) );
        }

        /// f( k, corner ), where k is the index of a in vertices(). The edges ab of the
        /// corners of a triangle are its three edges.
        template <typename F>
        void for_each_corner( F&& f ) const
        {
            for ( std::size_t t = 0; t < m_vertices.size() / 3; ++t )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const index_t a = m_vertices[ 3 * t + k ], b = m_vertices[ 3 * t + ( k + 1 ) % 3 ],
                                  c = m_vertices[ 3 * t + ( k + 2 ) % 3 ];
                    f( 3 * t + k, corner{ a, b, c, edge( a, b ), edge( a, c ) } );
                }
        }

        /// Per edge: the distance of the farthest opposite vertex of its triangles.
        [[nodiscard]] std::unordered_map<std::uint64_t, double> widths() const
        {
            std::unordered_map<std::uint64_t, double> width;
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    const double l = length( c.ab );
                    double& w = width[ edge_key( c.a, c.b ) ];
                    if ( l > 0 ) w = std::max( w, length( cross( c.ab, c.ac ) ) / l );
                } );
            return width;
        }

    private:
        const working_mesh& m_mesh;
        std::span<const index_t> m_vertices;
        std::unordered_set<std::uint64_t> m_inner_edges;
    };
} // namespace tetramesh::refine
