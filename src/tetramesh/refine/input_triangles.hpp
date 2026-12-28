#pragma once

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_set>
#include <utility>
#include <vector>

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
        input_triangles( const constrained_mesh& mesh, std::span<const index_t> triangles,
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
                for ( std::size_t k = 0; k < 3; ++k ) f( 3 * t + k, corner_at( 3 * t + k ) );
        }
        [[nodiscard]] corner corner_at( std::size_t k ) const
        {
            const index_t a = m_vertices[ k ], b = m_vertices[ next_corner( k ) ],
                          c = m_vertices[ previous_corner( k ) ];
            return { a, b, c, edge( a, b ), edge( a, c ) };
        }
        /// The corners at b and at c.
        [[nodiscard]] static std::size_t next_corner( std::size_t k ) { return k % 3 == 2 ? k - 2 : k + 1; }
        [[nodiscard]] static std::size_t previous_corner( std::size_t k ) { return k % 3 == 0 ? k + 2 : k - 1; }

        /// The distance of the farthest opposite vertex of the triangles at each of the edges
        /// (sorted edge keys); 0 without triangles.
        [[nodiscard]] std::vector<double> widths( std::span<const std::uint64_t> edges ) const
        {
            std::vector<double> width( edges.size(), 0.0 );
            if ( edges.empty() ) return width;
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    const std::uint64_t key = edge_key( c.a, c.b );
                    const auto at = std::lower_bound( edges.begin(), edges.end(), key );
                    if ( at == edges.end() || *at != key ) return;
                    double& w = width[ static_cast<std::size_t>( at - edges.begin() ) ];
                    if ( const double l = length( c.ab ); l > 0 ) w = std::max( w, length( cross( c.ab, c.ac ) ) / l );
                } );
            return width;
        }

    private:
        const constrained_mesh& m_mesh;
        std::span<const index_t> m_vertices;
        std::unordered_set<std::uint64_t> m_inner_edges;
    };
} // namespace tetramesh::refine
