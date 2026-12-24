#include "tetramesh/refine/tetrahedron_refiner.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        bool by_order( const candidate& a, const candidate& b )
        {
            return a.order < b.order;
        }

        // Removes and returns those that `chosen` accepts. Both parts keep their order.
        template <typename Predicate>
        std::vector<candidate> split_off( std::vector<candidate>& candidates, Predicate&& chosen )
        {
            const auto from = std::stable_partition( candidates.begin(), candidates.end(), std::not_fn( chosen ) );
            std::vector<candidate> rest( from, candidates.end() );
            candidates.erase( from, candidates.end() );
            return rest;
        }

        // Adds candidates in any order to a sorted list. Only the first one in the order of the
        // queue is kept for each tetrahedron.
        void merge_into( std::vector<candidate>& sorted, std::vector<candidate> added )
        {
            const auto by_tetrahedron = []( const candidate& a, const candidate& b )
            {
                return a.tetrahedron.id != b.tetrahedron.id ? a.tetrahedron.id < b.tetrahedron.id : by_order( a, b );
            };
            std::sort( added.begin(), added.end(), by_tetrahedron );
            const auto middle = static_cast<std::ptrdiff_t>( sorted.size() );
            sorted.insert( sorted.end(), added.begin(), added.end() );
            std::inplace_merge( sorted.begin(), sorted.begin() + middle, sorted.end(), by_tetrahedron );
            const auto repeated = std::ranges::unique( sorted, {},
                                                       []( const candidate& c )
                                                       {
                                                           return c.tetrahedron.id;
                                                       } );
            sorted.erase( repeated.begin(), repeated.end() );
        }
    } // namespace

    result<void> tetrahedron_refiner::advance()
    {
        const std::size_t waiting = m_steps.queue().tetrahedron_count() + m_held.size();
        if ( m_state.options.regions.number == 1 || waiting < m_runner.threshold() )
        {
            leave_sequential( std::exchange( m_held, {} ) );
            return refine_next();
        }
        return m_sequential.empty() ? run_rounds() : refine_next();
    }

    result<void> tetrahedron_refiner::refine_next()
    {
        if ( m_sequential.empty() )
            if ( const auto q = m_steps.queue().pop_tetrahedron() ) m_sequential.push_back( *q );
        if ( m_sequential.empty() ) return {};
        const queued_tetrahedron q = m_sequential.front();
        m_sequential.pop_front();
        if ( !m_state.is_current( q ) || m_steps.skipped( q.v ) || !m_state.is_bad( q.id ) ) return {};
        return m_steps.refine_tetrahedron( q.id );
    }

    result<void> tetrahedron_refiner::run_rounds()
    {
        std::vector<queued_tetrahedron> flat;
        std::vector<candidate> pending = take_candidates( flat );
        leave_sequential( split_off_unaffordable( pending ) );
        const std::size_t regions = m_runner.region_count( pending.size() );
        if ( regions < 2 )
        {
            leave_sequential( std::move( pending ) );
            m_sequential.insert( m_sequential.end(), flat.begin(), flat.end() );
            return {};
        }
        m_sequential.insert( m_sequential.end(), flat.begin(), flat.end() );
        // Large candidates go first, one at a time: points inserted around them before would
        // make the mesh much finer.
        if ( std::vector<candidate> large = split_off_large( pending ); !large.empty() )
        {
            leave_sequential( std::move( large ) );
            m_held = std::move( pending );
            return {};
        }
        std::vector<candidate> left_over;
        for ( std::size_t k = 0; k < m_state.options.max_rounds && pending.size() >= m_runner.threshold(); ++k )
        {
            auto left = m_rounds.run( pending, regions, m_steps.budget_left(),
                                      []( std::size_t, refinement_steps& steps, const candidate& c )
                                      {
                                          return steps.refine_tetrahedron( c.tetrahedron.id );
                                      } );
            if ( !left ) return left.error();
            left_over.insert( left_over.end(), left->sequential.begin(), left->sequential.end() );
            pending = std::move( left->retry );
        }
        left_over.insert( left_over.end(), pending.begin(), pending.end() );
        m_deferred += left_over.size();
        for ( const candidate& c : left_over ) m_sequential.push_back( c.tetrahedron );
        return {};
    }

    std::vector<candidate> tetrahedron_refiner::take_candidates( std::vector<queued_tetrahedron>& flat )
    {
        enum class role : char
        {
            dropped, ///< no longer in the mesh, given up, or good
            for_protection_pass,
            no_center, ///< without a finite circumcenter
            candidate,
        };
        struct entry
        {
            role what = role::dropped;
            vec center{};
        };
        const std::deque<queued_tetrahedron> queue = m_steps.queue().take_tetrahedra();
        std::vector<entry> entries( queue.size() );
        support::parallel_for(
            queue.size(), 1024, m_state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                for ( std::size_t j = begin; j < end; ++j )
                {
                    const queued_tetrahedron& q = queue[ j ];
                    if ( !m_state.is_current( q ) || m_steps.skipped( q.v ) || !m_state.is_bad( q.id ) ) continue;
                    entry& e = entries[ j ];
                    e.center = m_state.circumcenter( q.v );
                    if ( !geometry::is_finite( e.center ) )
                        e.what = role::no_center;
                    else
                        e.what = m_state.left_to_protection_pass( q.id, e.center ) ? role::for_protection_pass
                                                                                   : role::candidate;
                }
            } );

        std::vector<candidate> candidates = std::exchange( m_held, {} );
        std::erase_if( candidates,
                       [ & ]( const candidate& c )
                       {
                           return !m_state.is_current( c.tetrahedron ) || m_steps.skipped( c.tetrahedron.v );
                       } );
        std::vector<candidate> added;
        for ( std::size_t j = 0; j < queue.size(); ++j )
        {
            const queued_tetrahedron& q = queue[ j ];
            const auto& [ what, center ] = entries[ j ];
            if ( what == role::for_protection_pass ) m_steps.leave_to_protection_pass( q );
            if ( what == role::no_center ) flat.push_back( q );
            if ( what != role::candidate ) continue;
            const double radius = length( sub( m_state.mesh.position( q.v[ 0 ] ), center ) );
            added.push_back( { q, center, radius, m_next_order++ } );
        }
        // A tetrahedron can be queued more than once.
        merge_into( candidates, std::move( added ) );
        return candidates;
    }

    std::vector<candidate> tetrahedron_refiner::split_off_unaffordable( std::vector<candidate>& candidates ) const
    {
        const std::size_t points = m_steps.budget_left();
        if ( candidates.size() <= points ) return {};
        std::vector<std::uint64_t> orders;
        orders.reserve( candidates.size() );
        for ( const candidate& c : candidates ) orders.push_back( c.order );
        const auto first = orders.begin() + static_cast<std::ptrdiff_t>( points );
        std::nth_element( orders.begin(), first, orders.end() );
        return split_off( candidates,
                          [ & ]( const candidate& c )
                          {
                              return c.order >= *first;
                          } );
    }

    std::vector<candidate> tetrahedron_refiner::split_off_large( std::vector<candidate>& candidates ) const
    {
        const double ratio = m_state.options.large_candidate_ratio;
        if ( !( ratio > 0 ) ) return {};
        std::vector<double> radii;
        radii.reserve( candidates.size() );
        for ( const candidate& c : candidates ) radii.push_back( c.radius );
        const auto median = radii.begin() + static_cast<std::ptrdiff_t>( radii.size() / 2 );
        std::nth_element( radii.begin(), median, radii.end() );
        const double limit = ratio * *median;
        return split_off( candidates,
                          [ & ]( const candidate& c )
                          {
                              return c.radius > limit;
                          } );
    }

    void tetrahedron_refiner::leave_sequential( std::vector<candidate> candidates )
    {
        std::sort( candidates.begin(), candidates.end(), by_order );
        for ( const candidate& c : candidates ) m_sequential.push_back( c.tetrahedron );
    }
} // namespace tetramesh::refine
