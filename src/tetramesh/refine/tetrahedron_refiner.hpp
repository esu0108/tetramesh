#pragma once
// Refines the bad tetrahedra in the queue of the main loop: many at the same time in spatial
// regions, few one after another.

#include "tetramesh/refine/candidate_lists.hpp"
#include "tetramesh/refine/candidate_rounds.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_runner.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    class tetrahedron_refiner
    {
    public:
        tetrahedron_refiner( const refinement_state& state, refinement_steps& steps, region_runner& runner )
            : m_state( state ), m_steps( steps ), m_runner( runner ),
              m_rounds( state, runner, { .interior = 0.5, .segment = 1.0 / 16, .facet = 1.0 / 8 } )
        {
        }

        [[nodiscard]] bool empty() const
        {
            return m_steps.queue().tetrahedron_count() == 0 && m_sequential.empty() && m_waiting.empty();
        }
        /// Works on the next tetrahedron, or on many of them in rounds.
        [[nodiscard]] result<void> advance();
        /// How many tetrahedra could not be refined in the rounds.
        [[nodiscard]] std::size_t deferred() const noexcept { return m_deferred; }

    private:
        enum class next_step
        {
            none, ///< no longer in the mesh, given up, or good
            protection_pass,
            refine
        };
        [[nodiscard]] next_step next_step_for( const queued_tetrahedron& q ) const;

        // Refines the first of m_sequential, or else of the queue.
        [[nodiscard]] result<void> refine_next();
        // Empties the queue. Refines the candidates in rounds, or leaves the large ones to
        // refine_next() and lets the others wait.
        [[nodiscard]] result<void> run_rounds();
        [[nodiscard]] result<void> refine_in_rounds( std::vector<candidate> candidates );

        struct queue_contents
        {
            std::vector<candidate> candidates;    ///< in the order of the queue
            std::vector<queued_tetrahedron> flat; ///< without a finite circumcenter
        };
        // Empties the queue. Tetrahedra for the protection pass go there.
        [[nodiscard]] queue_contents take_queue();
        // All waiting candidates that are still to be refined.
        [[nodiscard]] std::vector<candidate> take_waiting();
        // Candidates with a larger circumsphere are refined before the others.
        [[nodiscard]] double largest_usual_radius( std::span<const candidate> candidates ) const;

        void leave_sequential( std::span<const queued_tetrahedron> tetrahedra );
        void leave_sequential( std::vector<candidate> candidates );

        const refinement_state& m_state;
        refinement_steps& m_steps;
        region_runner& m_runner;
        candidate_rounds m_rounds;
        // To be refined one after another, before the queue.
        std::deque<queued_tetrahedron> m_sequential;
        waiting_candidates m_waiting;
        std::uint64_t m_next_order = 0;
        std::size_t m_deferred = 0;
    };
} // namespace tetramesh::refine
