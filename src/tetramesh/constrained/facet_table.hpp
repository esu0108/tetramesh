#pragma once
// The facets, each a group of triangles, and the chains of segments on their borders.

#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/support/mesh_maps.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::constrained
{
    using support::triple;

    class facet_table
    {
    public:
        /// The arguments must outlive this. facet_of_triangle: empty if each triangle is a facet.
        facet_table( std::span<const index_t> triangles, std::span<const index_t> facet_of_triangle,
                     std::span<const segment_chain> chains );

        [[nodiscard]] std::size_t size() const noexcept { return m_starts.size() - 1; }
        [[nodiscard]] std::span<const index_t> triangles_of( std::size_t facet ) const
        {
            return std::span( m_order ).subspan( m_starts[ facet ], m_starts[ facet + 1 ] - m_starts[ facet ] );
        }
        /// Its entry of facet_of_triangle.
        [[nodiscard]] index_t name( std::size_t facet ) const { return name_at( m_order[ m_starts[ facet ] ] ); }
        [[nodiscard]] triple corners( index_t triangle ) const
        {
            const std::size_t i = 3 * std::size_t{ triangle };
            return { m_triangles[ i ], m_triangles[ i + 1 ], m_triangles[ i + 2 ] };
        }
        /// nullptr for an edge inside of a facet.
        [[nodiscard]] const segment_chain* chain_at( index_t a, index_t b ) const
        {
            const auto it = m_chain_of_edge.find( support::edge_key( a, b ) );
            return it == m_chain_of_edge.end() ? nullptr : &m_chains[ it->second ];
        }

        /// Whether each edge without a chain is between two triangles of a facet.
        [[nodiscard]] bool are_closed() const;

    private:
        [[nodiscard]] index_t name_at( index_t t ) const { return m_names.empty() ? t : m_names[ t ]; }

        std::span<const index_t> m_triangles;
        std::span<const index_t> m_names; ///< per triangle, or empty
        std::span<const segment_chain> m_chains;
        std::vector<index_t> m_order;      ///< the triangles by facet
        std::vector<std::size_t> m_starts; ///< of the facets in m_order, and the end
        support::edge_hash_map<std::size_t> m_chain_of_edge;
    };
} // namespace tetramesh::constrained
