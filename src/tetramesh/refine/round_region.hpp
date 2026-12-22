#pragma once
// A region of a parallel round of the refinement: what it may change, and what it records
// for the time after the round.

#include "tetramesh/refine/constrained_editor.hpp"
#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/region_rounds.hpp"
#include "tetramesh/refine/segment_chains.hpp"

#include <vector>

namespace tetramesh::refine
{
    struct round_region
    {
        region_id id = no_region;
        std::vector<region_id>* vertex_region = nullptr;
        round_access access;
        constraint_changes changes;
        std::vector<chain_point> chain_points; ///< added to the chains after the round

        /// The tetrahedron being refined needs something else, and is tried again later.
        bool deferred = false;
        bool sequential = false;

        [[nodiscard]] bool owns( index_t v ) const { return ( *vertex_region )[ v ] == id; }
    };
} // namespace tetramesh::refine
