#pragma once
// The queues of the refinement. The main loop has one, and so has each region of a parallel
// round.

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/distinct_queue.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <optional>
#include <utility>

namespace tetramesh::refine
{
    using namespace editing;

    /// Subsegments and subfacets.
    struct constraint_list
    {
        std::deque<std::uint64_t> edges;
        std::deque<triple> faces;

        [[nodiscard]] std::size_t size() const noexcept { return edges.size() + faces.size(); }
        void sort();
    };

    /// Constraints that may be encroached, and tetrahedra that may be bad. An entry can be
    /// outdated: what takes it out has to check it.
    class work_queue
    {
    public:
        using edge_queue = distinct_queue<std::uint64_t, support::mix_hash>;
        using face_queue = distinct_queue<triple, support::triple_hash>;

        work_queue( const constrained_mesh& mesh, const constraint_table& constraints )
            : m_mesh( mesh ), m_constraints( constraints )
        {
        }

        void push( std::uint64_t edge ) { m_edges.push( edge ); }
        void push( const triple& face ) { m_faces.push( face ); }
        void push( const queued_tetrahedron& q ) { m_tetrahedra.push_back( q ); }
        void push( const constraint_list& constraints );
        void append_tetrahedra( const work_queue& other );
        /// A new tetrahedron, and the constraints among its faces and edges.
        void push_created( index_t t );
        /// Every constraint of the mesh, in a fixed order.
        void push_all_constraints();

        [[nodiscard]] std::size_t constraint_count() const noexcept { return m_edges.size() + m_faces.size(); }
        [[nodiscard]] std::size_t tetrahedron_count() const noexcept { return m_tetrahedra.size(); }

        // These take out the first entry, if there is one.
        [[nodiscard]] std::optional<edge_queue::entry> pop_edge() { return m_edges.pop(); }
        [[nodiscard]] std::optional<face_queue::entry> pop_face() { return m_faces.pop(); }
        [[nodiscard]] std::optional<queued_tetrahedron> pop_tetrahedron();
        // These take out all entries.
        [[nodiscard]] constraint_list take_constraints() { return { m_edges.take(), m_faces.take() }; }
        [[nodiscard]] std::deque<queued_tetrahedron> take_tetrahedra() { return std::exchange( m_tetrahedra, {} ); }

        void clear_constraints();
        void clear();

    private:
        const constrained_mesh& m_mesh;
        const constraint_table& m_constraints;
        edge_queue m_edges;
        face_queue m_faces;
        std::deque<queued_tetrahedron> m_tetrahedra;
    };
} // namespace tetramesh::refine
