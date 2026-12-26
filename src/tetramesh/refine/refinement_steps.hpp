#pragma once
// The single steps of the refinement: split a constraint, or refine a tetrahedron. The main
// loop has one of these, and so has each region of a parallel round.

#include "tetramesh/refine/constraint_steps.hpp"
#include "tetramesh/refine/step_context.hpp"
#include "tetramesh/refine/tetrahedron_steps.hpp"

#include <cstddef>
#include <span>

namespace tetramesh::refine
{
    class refinement_steps
    {
    public:
        /// For the main loop.
        explicit refinement_steps( refinement_state& state );
        /// For a region, which may add `budget` points.
        refinement_steps( refinement_steps& main, refinement_region& region, std::size_t budget );
        refinement_steps( const refinement_steps& ) = delete;
        refinement_steps& operator=( const refinement_steps& ) = delete;

        /// What the steps created and nobody has looked at yet.
        [[nodiscard]] work_queue& queue() noexcept { return m_context.queue; }
        [[nodiscard]] const work_queue& queue() const noexcept { return m_context.queue; }

        /// Splits the first constraint of the queue if it is encroached. A region leaves those
        /// it does not own to the main loop.
        [[nodiscard]] result<void> split_next_constraint() { return m_constraints.split_next(); }
        /// The same until no constraint is queued.
        [[nodiscard]] result<void> split_constraints();
        /// Inserts the circumcenter of t, or splits the constraints in its way. t must be bad
        /// and not left to the protection pass.
        [[nodiscard]] result<void> refine_tetrahedron( index_t t ) { return m_tetrahedra.refine( t ); }
        /// Inserts p only if no constraint has to be split for it. Returns its id, or
        /// invalid_index. t: where the search for p begins.
        [[nodiscard]] index_t insert_unhindered( const vec& p, index_t t );
        /// Whether the last step has to be tried again. Clears the mark.
        [[nodiscard]] deferral take_deferral() { return m_context.region.take_deferral(); }

        void leave_to_protection_pass( const queued_tetrahedron& q ) { m_tetrahedra.leave_to_protection_pass( q ); }
        /// Given up, or left to the protection pass.
        [[nodiscard]] bool skipped( const tetrahedron_vertices& v ) const
        {
            return m_context.skipped.contains( support::sorted( v ) );
        }

        /// Flips faces around these tetrahedra until the mesh is Delaunay there.
        void restore_delaunay( std::span<const index_t> tetrahedra )
        {
            m_context.inserter.restore_delaunay( tetrahedra );
        }

        void set_budget( std::size_t points ) noexcept { m_context.inserter.set_budget( points ); }
        [[nodiscard]] std::size_t budget_left() const noexcept { return m_context.inserter.budget(); }
        [[nodiscard]] step_counts counts() const;

        /// Extends the data per tetrahedron and per point to the slots reserved for a round.
        void ensure_slots();
        /// Takes over the changes and the open work of a region once its round is over.
        void merge( const refinement_steps& region );

    private:
        step_context m_context;
        constraint_steps m_constraints;
        tetrahedron_steps m_tetrahedra;
        step_counts m_merged; // of the regions
    };
} // namespace tetramesh::refine
