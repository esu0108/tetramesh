#pragma once
// Refines the bad tetrahedra in the queue of the main loop: many at the same time in spatial
// regions, few one after another.

#include "tetramesh/refine/candidate_rounds.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_runner.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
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
            return m_steps.queue().tetrahedron_count() == 0 && m_sequential.empty() && m_held.empty();
        }
        /// Works on the next tetrahedron, or on many of them in rounds.
        [[nodiscard]] result<void> advance();
        /// How many tetrahedra could not be refined in the rounds.
        [[nodiscard]] std::size_t deferred() const noexcept { return m_deferred; }

    private:
        // Refines the first of m_sequential, or else of the queue.
        [[nodiscard]] result<void> refine_next();
        // Lists of candidates are in the order of their tetrahedra, each once.

        // Empties the queue. Each candidate for a round goes on to one of three places: a
        // round, m_sequential or m_held.
        [[nodiscard]] result<void> run_rounds();

        // The held candidates and those of the queue. flat: gets the tetrahedra without a
        // finite circumcenter.
        [[nodiscard]] std::vector<candidate> take_candidates( std::vector<queued_tetrahedron>& flat );
        // Removes and returns the last ones in the order of the queue, for which there is no
        // point left.
        [[nodiscard]] std::vector<candidate> split_off_unaffordable( std::vector<candidate>& candidates ) const;
        // Removes and returns those with a circumsphere far above the median.
        [[nodiscard]] std::vector<candidate> split_off_large( std::vector<candidate>& candidates ) const;
        // In the order of the queue.
        void leave_sequential( std::vector<candidate> candidates );

        const refinement_state& m_state;
        refinement_steps& m_steps;
        region_runner& m_runner;
        candidate_rounds m_rounds;
        // To be refined one after another, before the queue.
        std::deque<queued_tetrahedron> m_sequential;
        // Candidates that wait until m_sequential is done.
        std::vector<candidate> m_held;
        std::uint64_t m_next_order = 0;
        std::size_t m_deferred = 0;
    };
} // namespace tetramesh::refine
