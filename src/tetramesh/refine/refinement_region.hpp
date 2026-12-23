#pragma once
// A region of a parallel round of the refinement: what it may change, and what it records
// to be applied after it.

#include "tetramesh/refine/constrained_editor.hpp"
#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/segment_chains.hpp"

#include <algorithm>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    /// When to try a step again that needed more than its region.
    enum class deferral
    {
        none,
        next_round,
        sequential, ///< after the rounds, by the main loop
    };

    struct refinement_region
    {
        round_access access;
        constraint_changes changes;
        std::vector<chain_point> chain_points; ///< added to the chains after the round

        deferral later = deferral::none; ///< whether to try the current step again
    };

    /// The region that steps work for: none in the main loop, which owns every vertex and
    /// defers nothing.
    class current_region
    {
    public:
        explicit current_region( refinement_region* region ) : m_region( region ) {}

        [[nodiscard]] refinement_region* get() const noexcept { return m_region; }
        [[nodiscard]] bool in_round() const noexcept { return m_region != nullptr; }
        [[nodiscard]] bool owns( index_t v ) const { return m_region == nullptr || m_region->access.region.owns( v ); }
        [[nodiscard]] bool owns( std::span<const index_t> vertices ) const
        {
            return m_region == nullptr || m_region->access.region.owns( vertices );
        }

        /// Marks the current step to be tried again. The later of two deferrals counts.
        void defer( deferral later )
        {
            if ( m_region != nullptr ) m_region->later = std::max( m_region->later, later );
        }
        [[nodiscard]] bool deferred() const { return m_region != nullptr && m_region->later != deferral::none; }
        /// Returns the mark of the current step and clears it.
        [[nodiscard]] deferral take_deferral()
        {
            return m_region != nullptr ? std::exchange( m_region->later, deferral::none ) : deferral::none;
        }

    private:
        refinement_region* m_region;
    };
} // namespace tetramesh::refine
