#pragma once
// Splits the encroached constraints in the queue of the main loop: many at the same time in
// spatial regions, few one after another.

#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_runner.hpp"

#include <cstddef>

namespace tetramesh::refine
{
    class constraint_splitter
    {
    public:
        constraint_splitter( const refinement_state& state, refinement_steps& steps, region_runner& runner )
            : m_state( state ), m_steps( steps ), m_runner( runner )
        {
        }

        [[nodiscard]] bool empty() const noexcept { return m_steps.queue().constraint_count() == 0; }
        /// Works on the next constraint, or on all of them in rounds.
        [[nodiscard]] result<void> advance();

    private:
        // For a round with the queue as it is. Less than 2: no round.
        [[nodiscard]] std::size_t region_count() const;
        [[nodiscard]] std::size_t fewest_for_round() const;
        [[nodiscard]] result<void> run_rounds();
        [[nodiscard]] result<void> run_round( std::size_t regions );

        const refinement_state& m_state;
        refinement_steps& m_steps;
        region_runner& m_runner;
        // How many constraints at the front of the queue the last rounds could not split in a
        // region. They are done one after another before the next round.
        std::size_t m_left_by_rounds = 0;
        double m_point_rate = 0.25; // points per constraint in the last round
    };
} // namespace tetramesh::refine
