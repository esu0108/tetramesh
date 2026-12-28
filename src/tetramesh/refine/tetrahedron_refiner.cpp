#include "tetramesh/refine/tetrahedron_refiner.hpp"

#include "tetramesh/support/parallel.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    result<void> tetrahedron_refiner::advance()
    {
        const std::size_t waiting = m_steps.queue().tetrahedron_count() + m_waiting.size();
        if ( m_state.options.regions.number == 1 || waiting < m_runner.threshold() )
        {
            leave_sequential( m_waiting.take( m_state.options.threads ) );
            return refine_next();
        }
        return m_sequential.empty() ? run_rounds() : refine_next();
    }

    tetrahedron_refiner::next_step tetrahedron_refiner::next_step_for( const queued_tetrahedron& q ) const
    {
        if ( !m_state.is_current( q ) || m_steps.skipped( q.v ) || !m_state.is_bad( q.id ) ) return next_step::none;
        return m_state.left_to_protection_pass( q.id, m_state.circumcenter( q.v ) ) ? next_step::protection_pass
                                                                                    : next_step::refine;
    }

    result<void> tetrahedron_refiner::refine_next()
    {
        if ( m_sequential.empty() )
            if ( const auto q = m_steps.queue().pop_tetrahedron() ) m_sequential.push_back( *q );
        if ( m_sequential.empty() ) return {};
        const queued_tetrahedron q = m_sequential.front();
        m_sequential.pop_front();
        const next_step step = next_step_for( q );
        if ( step == next_step::refine ) return m_steps.refine_tetrahedron( q.id );
        if ( step == next_step::protection_pass ) m_steps.leave_to_protection_pass( q );
        return {};
    }

    result<void> tetrahedron_refiner::run_rounds()
    {
        auto [ candidates, flat ] = take_queue();
        const bool some_waited = !m_waiting.empty();
        // Large candidates go first, one at a time: points inserted around them before would
        // make the mesh much finer.
        std::vector<candidate> first = m_waiting.join( std::move( candidates ) );
        if ( some_waited && !( first.empty() && flat.empty() ) )
        {
            leave_sequential( std::move( first ) );
            leave_sequential( flat );
            return {};
        }
        std::vector<candidate> pending = take_waiting();
        // There is no point left for these.
        leave_sequential( split_off_after( pending, m_steps.budget_left() ) );
        if ( m_runner.region_count( pending.size() ) < 2 )
        {
            leave_sequential( std::move( pending ) );
            leave_sequential( flat );
            return {};
        }
        leave_sequential( flat );
        const double radius = largest_usual_radius( pending );
        first = split_off_first( pending, radius );
        if ( first.empty() ) return refine_in_rounds( std::move( pending ) );
        leave_sequential( std::move( first ) );
        m_waiting.hold( std::move( pending ), radius );
        return {};
    }

    result<void> tetrahedron_refiner::refine_in_rounds( std::vector<candidate> candidates )
    {
        std::vector<candidate> left_over;
        std::size_t regions = 0;
        for ( std::size_t k = 0; k < m_state.options.max_rounds; ++k )
        {
            regions = m_runner.region_count( candidates.size(), regions );
            if ( regions < 2 ) break;
            auto left = m_rounds.run( candidates, regions, m_steps.budget_left(),
                                      []( std::size_t, refinement_steps& steps, const candidate& c )
                                      {
                                          return steps.refine_tetrahedron( c.tetrahedron.id );
                                      } );
            if ( !left ) return std::unexpected( left.error() );
            left_over.insert( left_over.end(), left->sequential.begin(), left->sequential.end() );
            candidates = std::move( left->retry );
        }
        left_over.insert( left_over.end(), candidates.begin(), candidates.end() );
        m_deferred += left_over.size();
        for ( const candidate& c : left_over ) m_sequential.push_back( c.tetrahedron );
        return {};
    }

    tetrahedron_refiner::queue_contents tetrahedron_refiner::take_queue()
    {
        struct part
        {
            queue_contents contents;
            std::vector<queued_tetrahedron> for_protection_pass;
        };
        const std::deque<queued_tetrahedron> queue = m_steps.queue().take_tetrahedra();
        const auto parts = support::map_chunks<part>(
            queue.size(), 1024, m_state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                part p;
                for ( std::size_t j = begin; j < end; ++j )
                {
                    const queued_tetrahedron& q = queue[ j ];
                    const next_step step = next_step_for( q );
                    if ( step == next_step::protection_pass ) p.for_protection_pass.push_back( q );
                    if ( step != next_step::refine ) continue;
                    const vec center = m_state.circumcenter( q.v );
                    if ( !geometry::is_finite( center ) )
                        p.contents.flat.push_back( q );
                    else
                        p.contents.candidates.push_back( { q, center,
                                                           length( sub( m_state.mesh.position( q.v[ 0 ] ), center ) ),
                                                           m_next_order + j,
                                                           m_state.input_bounds.contains( center ) } );
                }
                return p;
            } );
        m_next_order += queue.size();
        queue_contents all;
        for ( const part& p : parts )
        {
            const auto& [ candidates, flat ] = p.contents;
            all.candidates.insert( all.candidates.end(), candidates.begin(), candidates.end() );
            all.flat.insert( all.flat.end(), flat.begin(), flat.end() );
            for ( const queued_tetrahedron& q : p.for_protection_pass ) m_steps.leave_to_protection_pass( q );
        }
        return all;
    }

    std::vector<candidate> tetrahedron_refiner::take_waiting()
    {
        std::vector<candidate> candidates = m_waiting.take( m_state.options.threads );
        const auto parts = support::map_chunks<std::vector<candidate>>(
            candidates.size(), 4096, m_state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                std::vector<candidate> part;
                for ( std::size_t j = begin; j < end; ++j )
                    if ( const queued_tetrahedron& q = candidates[ j ].tetrahedron;
                         m_state.is_current( q ) && !m_steps.skipped( q.v ) )
                        part.push_back( candidates[ j ] );
                return part;
            } );
        candidates.clear();
        for ( const auto& part : parts ) candidates.insert( candidates.end(), part.begin(), part.end() );
        return candidates;
    }

    double tetrahedron_refiner::largest_usual_radius( std::span<const candidate> candidates ) const
    {
        const double ratio = m_state.options.large_candidate_ratio;
        return ratio > 0 ? ratio * median_radius( candidates ) : std::numeric_limits<double>::infinity();
    }

    void tetrahedron_refiner::leave_sequential( std::span<const queued_tetrahedron> tetrahedra )
    {
        m_sequential.insert( m_sequential.end(), tetrahedra.begin(), tetrahedra.end() );
    }

    void tetrahedron_refiner::leave_sequential( std::vector<candidate> candidates )
    {
        leave_sequential( in_queue_order( std::move( candidates ) ) );
    }
} // namespace tetramesh::refine
