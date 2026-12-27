#pragma once
// The flips that restore the Delaunay property: which one removes a face, if any. Refinement
// and the recovery of the boundary make the change themselves.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/function_ref.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <optional>
#include <span>

namespace tetramesh::delaunay
{
    using support::triple;

    /// A face between two finite tetrahedra: t, with d opposite, and neighbor, with e opposite.
    struct inner_face
    {
        index_t t, neighbor;
        triple vertices; ///< d is on the positive side
        index_t d, e;
    };
    /// Face i of the finite tetrahedron t; nothing if it is on the hull.
    [[nodiscard]] std::optional<inner_face> inner_face_at( const triangulation& tr, index_t t, std::size_t i );

    /// e is inside the circumsphere of t.
    [[nodiscard]] bool violates_delaunay( const triangulation& tr, const inner_face& f );

    /// Where the line de passes the edge from vertex k of the face to the next one. positive: on
    /// the side of the face. Otherwise the face can only be removed together with the edge.
    [[nodiscard]] geometry::sign side_of_edge( const triangulation& tr, const inner_face& f, std::size_t k );

    struct flip_constraints
    {
        support::function_ref<bool( index_t, index_t )> has_edge;
        support::function_ref<bool( const triple& )> has_face; ///< the vertices in any order
        /// Whether an edge between two of the faces can be flipped inside of their facet.
        support::function_ref<bool( const triple&, const triple& )> are_in_one_facet;
    };

    /// Tetrahedra, and those with the edge de that replace them. All are positively oriented.
    class lawson_flip
    {
    public:
        [[nodiscard]] std::span<const index_t> old() const { return std::span( m_old ).first( m_old_count ); }
        [[nodiscard]] std::span<const std::array<index_t, 4>> now() const
        {
            return std::span( m_now ).first( m_now_count );
        }
        /// For each new one, the old one whose place it takes. Several can take the same.
        [[nodiscard]] std::span<const index_t> parents() const { return std::span( m_parents ).first( m_now_count ); }
        /// The edge that de replaces, if there is one.
        [[nodiscard]] const std::optional<std::array<index_t, 2>>& removed_edge() const { return m_removed_edge; }

    private:
        friend std::optional<lawson_flip> find_flip( const triangulation&, const inner_face&, const flip_constraints& );

        void remove( index_t t ) { m_old[ m_old_count++ ] = t; }
        void add( const std::array<index_t, 4>& v, index_t parent )
        {
            m_now[ m_now_count ] = v;
            m_parents[ m_now_count++ ] = parent;
        }

        std::array<index_t, 4> m_old{};
        std::array<std::array<index_t, 4>, 4> m_now{};
        std::array<index_t, 4> m_parents{};
        std::size_t m_old_count = 0, m_now_count = 0;
        std::optional<std::array<index_t, 2>> m_removed_edge;
    };

    /// The flip that removes the face, which is no constraint: 2-3, 3-2 or, if de crosses an
    /// edge, 4-4 (on the hull 2-2).
    [[nodiscard]] std::optional<lawson_flip> find_flip( const triangulation& tr, const inner_face& f,
                                                        const flip_constraints& constraints );

    /// Signs that contradict each other can ask for more and more flips. A bound for them.
    [[nodiscard]] inline std::size_t max_flip_checks( const triangulation& tr )
    {
        return 64 * tr.slot_count() + 1024;
    }
} // namespace tetramesh::delaunay
