#pragma once

#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"

#include <cstdint>

namespace tetramesh::editing
{
    /// The changes made by a region of a parallel round, applied after it in the order of
    /// the regions. Regions never change the same constraint.
    struct constraint_changes
    {
        face_map faces; ///< new facet; invalid_index: removed
        edge_map edges; ///< new segment, or removed_segment
        static constexpr input_segment removed_segment{ invalid_index, invalid_index };

        void apply_to( constrained_mesh& mesh ) const;
    };

    class constraint_table
    {
    public:
        /// changes: nullptr outside rounds.
        explicit constraint_table( constrained_mesh& mesh, constraint_changes* changes = nullptr )
            : m_mesh( mesh ), m_changes( changes )
        {
        }

        /// Whether a face or an edge of the tetrahedron can be a constraint. Most have too few
        /// vertices for one, which saves looking up each of them.
        [[nodiscard]] bool may_have_face( const tetrahedron_vertices& v ) const
        {
            return m_mesh.tr().store().count_possibly_constrained( v ) >= 3;
        }
        [[nodiscard]] bool may_have_edge( const tetrahedron_vertices& v ) const
        {
            return m_mesh.tr().store().count_possibly_constrained( v ) >= 2;
        }

        /// nullptr if the face is none. Valid until the next change.
        [[nodiscard]] const index_t* find_face( const triple& f ) const;
        [[nodiscard]] bool has_face( const triple& f ) const { return find_face( f ) != nullptr; }
        /// The vertices in any order.
        [[nodiscard]] bool is_constraint( const triple& f ) const { return has_face( support::sorted( f ) ); }
        void set_face( const triple& f, index_t facet );
        void erase_face( const triple& f );

        /// nullptr if the edge is none.
        [[nodiscard]] const input_segment* find_edge( std::uint64_t k ) const;
        [[nodiscard]] bool has_edge( std::uint64_t k ) const { return find_edge( k ) != nullptr; }
        void set_edge( std::uint64_t k, const input_segment& segment );
        void erase_edge( std::uint64_t k );

    private:
        constrained_mesh& m_mesh;
        constraint_changes* m_changes;
    };
} // namespace tetramesh::editing
