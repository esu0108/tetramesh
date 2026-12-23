#pragma once
// The queues of the refinement. The main loop has one, and so has each region of a parallel
// round.

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/encroachment.hpp"
#include "tetramesh/refine/refinement_state.hpp"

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
        [[nodiscard]] bool empty() const noexcept { return edges.empty() && faces.empty(); }
        void append( const constraint_list& other );
        void sort_unique();
    };

    /// Constraints that may be encroached, and tetrahedra that may be bad. An entry can be
    /// outdated: what takes it out has to check it.
    class work_queue
    {
    public:
        /// hints: told in which tetrahedron a queued constraint lies.
        work_queue( const working_mesh& mesh, const constraint_table& constraints, encroachment& hints )
            : m_mesh( mesh ), m_constraints( constraints ), m_hints( hints )
        {
        }

        void push( std::uint64_t edge ) { m_waiting.edges.push_back( edge ); }
        void push( const triple& face ) { m_waiting.faces.push_back( face ); }
        void push( const queued_tetrahedron& q ) { m_tetrahedra.push_back( q ); }
        void push( const constraint_list& constraints ) { m_waiting.append( constraints ); }
        void append_tetrahedra( const work_queue& other );
        /// A new tetrahedron, and the constraints among its faces and edges.
        void push_created( index_t t );
        /// Every constraint of the mesh, in a fixed order.
        void push_all_constraints();

        [[nodiscard]] std::size_t constraint_count() const noexcept { return m_waiting.size(); }
        [[nodiscard]] std::size_t tetrahedron_count() const noexcept { return m_tetrahedra.size(); }

        // These take out the first entry, if there is one.
        [[nodiscard]] std::optional<std::uint64_t> pop_edge() { return pop( m_waiting.edges ); }
        [[nodiscard]] std::optional<triple> pop_face() { return pop( m_waiting.faces ); }
        [[nodiscard]] std::optional<queued_tetrahedron> pop_tetrahedron() { return pop( m_tetrahedra ); }
        // These take out all entries.
        [[nodiscard]] constraint_list take_constraints() { return std::exchange( m_waiting, {} ); }
        [[nodiscard]] std::deque<queued_tetrahedron> take_tetrahedra() { return std::exchange( m_tetrahedra, {} ); }

        void clear_constraints() { m_waiting = {}; }
        void clear();

    private:
        template <typename T>
        static std::optional<T> pop( std::deque<T>& queue )
        {
            if ( queue.empty() ) return std::nullopt;
            const T first = queue.front();
            queue.pop_front();
            return first;
        }

        const working_mesh& m_mesh;
        const constraint_table& m_constraints;
        encroachment& m_hints;
        constraint_list m_waiting;
        std::deque<queued_tetrahedron> m_tetrahedra;
    };
} // namespace tetramesh::refine
