#pragma once
// The steps of the refinement that improve a bad tetrahedron.

#include "tetramesh/refine/constraint_steps.hpp"
#include "tetramesh/refine/step_context.hpp"

#include <optional>
#include <vector>

namespace tetramesh::refine
{
    class tetrahedron_steps
    {
    public:
        tetrahedron_steps( step_context& context, constraint_steps& constraints )
            : m_context( context ), m_state( context.state ), m_region( context.region ),
              m_inserter( context.inserter ), m_constraints( constraints )
        {
        }

        /// Inserts the circumcenter of t, or splits the constraints in its way. If t is still
        /// in the mesh after a split, it is queued again. t must be bad and not left to the
        /// protection pass.
        [[nodiscard]] result<void> refine( index_t t );
        /// The main loop does not try it again.
        void leave_to_protection_pass( const queued_tetrahedron& q );

        [[nodiscard]] const step_counts& counts() const noexcept { return m_counts; }

    private:
        [[nodiscard]] result<void> insert_circumcenter( const queued_tetrahedron& q );
        // A constraint is split for the shape of a tetrahedron only if that makes no edge
        // shorter than those of the tetrahedron.
        [[nodiscard]] result<void> split_blocking_face( const queued_tetrahedron& q );
        [[nodiscard]] result<void> split_encroached( const queued_tetrahedron& q );
        // The circumcenter cannot be inserted. If the tetrahedron is above the size, its
        // longest edge is split instead, once.
        [[nodiscard]] result<void> give_up( const queued_tetrahedron& q );
        [[nodiscard]] result<void> split_longest_edge( const queued_tetrahedron& q );
        // Inserts the midpoint of the longest edge as an interior point.
        [[nodiscard]] result<void> insert_midpoint( const queued_tetrahedron& q, const vec& midpoint );
        // A subfacet with the edge ab, if there is one.
        std::optional<triple> subfacet_at( index_t a, index_t b );

        step_context& m_context;
        refinement_state& m_state;
        current_region& m_region;
        point_inserter& m_inserter;
        constraint_steps& m_constraints;
        step_counts m_counts;
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::refine
