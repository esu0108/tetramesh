#pragma once

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/encroachment.hpp"
#include "tetramesh/refine/given_up.hpp"
#include "tetramesh/refine/point_inserter.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_region.hpp"
#include "tetramesh/refine/splittable_constraints.hpp"
#include "tetramesh/refine/work_queue.hpp"

namespace tetramesh::refine
{
    using namespace editing;

    /// What the steps for constraints and those for tetrahedra share. The main loop has one,
    /// and so has each region of a parallel round.
    struct step_context
    {
        refinement_state& state;
        current_region region;
        constraint_table constraints;
        encroachment encroached;
        work_queue queue;
        given_up skipped;
        splittable_constraints splittable;
        point_inserter inserter;

        /// region: nullptr for the main loop. main: that of the main loop, for a region.
        step_context( refinement_state& s, refinement_region* r, const step_context* main )
            : state( s ), region( r ), constraints( s.mesh, r != nullptr ? &r->changes : nullptr ),
              encroached( s, constraints ), queue( s.mesh, constraints, encroached ),
              skipped( main != nullptr ? &main->skipped : nullptr ), splittable( constraints, skipped ),
              inserter( s, constraints, splittable, queue, region )
        {
        }
        step_context( const step_context& ) = delete;
        step_context& operator=( const step_context& ) = delete;
    };
} // namespace tetramesh::refine
