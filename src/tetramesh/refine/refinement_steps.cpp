#include "tetramesh/refine/refinement_steps.hpp"

namespace tetramesh::refine
{
    refinement_steps::refinement_steps( refinement_state& state )
        : m_context( state, nullptr, nullptr ), m_constraints( m_context ), m_tetrahedra( m_context, m_constraints )
    {
    }

    refinement_steps::refinement_steps( refinement_steps& main, refinement_region& region, std::size_t budget )
        : m_context( main.m_context.state, &region, &main.m_context ), m_constraints( m_context ),
          m_tetrahedra( m_context, m_constraints )
    {
        set_budget( budget );
    }

    result<void> refinement_steps::split_constraints()
    {
        while ( queue().constraint_count() > 0 )
        {
            m_context.state.options.progress.check();
            if ( auto r = split_next_constraint(); !r ) return r;
        }
        return {};
    }

    index_t refinement_steps::insert_unhindered( const vec& p, index_t t )
    {
        return m_context.inserter.insert_interior( p, t ).id;
    }

    step_counts refinement_steps::counts() const
    {
        step_counts c = m_merged;
        c += m_context.inserter.counts();
        c += m_constraints.counts();
        c += m_tetrahedra.counts();
        return c;
    }

    void refinement_steps::ensure_slots()
    {
        refinement_state& state = m_context.state;
        state.mesh.ensure_slots();
        if ( state.floor.has_local() ) state.floor.feature_size().resize( state.mesh.tr.store().size(), 0.0 );
    }

    void refinement_steps::merge( const refinement_steps& region )
    {
        const refinement_region& r = *region.m_context.region.get();
        r.changes.apply_to( m_context.state.mesh );
        for ( const chain_point& p : r.chain_points ) m_context.state.chains.add( p );
        m_context.skipped.merge( region.m_context.skipped );
        queue().append_tetrahedra( region.queue() );
        queue().push( region.m_constraints.left() );
        const step_counts done = region.counts();
        m_context.inserter.spend( done.points() );
        m_merged += done;
    }
} // namespace tetramesh::refine
