#pragma once
// A surface whose triangles are split, removed and joined.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/union_find.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::arrangement
{
    using support::triple;

    struct working_surface
    {
        std::vector<geometry::point3d> points;
        std::vector<triple> triangles;
        std::vector<std::int32_t> surface_ids; ///< empty or per triangle
        std::vector<index_t> sources;          ///< per triangle; invalid_index: none
        std::vector<index_t> bodies;           ///< per triangle: the body that it is a part of
        std::vector<index_t> sides;            ///< empty or per triangle: a number for what is on its sides
        std::vector<std::array<index_t, 2>> segments;

        /// That is no part of a body or of a triangle of the input.
        void add_triangle( const triple& t, std::int32_t surface_id );
        /// Of triangle t: everything but the corners is the same.
        void add_part( std::size_t t, const triple& corners );
        /// Returns the number of removed triangles.
        std::size_t remove_triangles( const std::vector<char>& removed );
        /// Adds the triangles of a surface with the same points, as other bodies.
        void append( const working_surface& other );
        /// In the order of the input; added triangles last.
        void sort_by_source();
        /// v becomes new_id[ v ]. Segments that become points or copies are removed.
        void rename_vertices( const std::vector<index_t>& new_id );
        /// Those of the triangles, in ascending order.
        [[nodiscard]] std::vector<index_t> used_vertices() const;
        [[nodiscard]] geometry::bounding_box box_of( const triple& t ) const;
        /// The longest side of the bounding box of the triangles.
        [[nodiscard]] double extent() const;
        /// Not of length 1.
        [[nodiscard]] geometry::point3d normal( const triple& t ) const;
    };

    /// The triangles at each edge.
    class edge_table
    {
    public:
        explicit edge_table( const std::vector<triple>& triangles );

        /// Edge i of the triangle is from corner i to corner i + 1.
        struct use
        {
            std::uint64_t key; ///< edge_key
            index_t triangle;
            std::uint32_t edge;
        };

        /// Empty if there is none.
        [[nodiscard]] std::span<const use> at( std::uint64_t key ) const;

        /// Calls f( uses ) per edge.
        template <class F>
        void for_each( F&& f ) const
        {
            for ( std::size_t i = 0; i < m_uses.size(); )
            {
                std::size_t j = i;
                while ( j < m_uses.size() && m_uses[ j ].key == m_uses[ i ].key ) ++j;
                f( std::span<const use>( m_uses ).subspan( i, j - i ) );
                i = j;
            }
        }

    private:
        std::vector<use> m_uses; // sorted
    };

    /// Sets of vertices that are connected by triangles.
    [[nodiscard]] support::union_find connected_pieces( const working_surface& s );

    [[nodiscard]] inline std::array<index_t, 2> edge_of( const triple& t, std::size_t i )
    {
        return { t[ i ], t[ ( i + 1 ) % 3 ] };
    }
} // namespace tetramesh::arrangement
