#include "tetramesh/refine/protection_pass.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cstddef>
#include <deque>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        // Smallest distance to other points, relative to the radius of the region.
        constexpr double guard_radius_ratio = 0.5;
    } // namespace

    result<std::size_t> protection_pass::run()
    {
        if ( m_state.protection.empty() ) return std::size_t{ 0 };
        m_vertices.look_up_all( m_state.options.threads );
        const std::size_t before = m_steps.counts().interior_points;
        m_steps.queue().clear();
        std::vector<queued_tetrahedron> work;
        for ( index_t t = 0; t < m_state.mesh.tr().slot_count(); ++t )
            if ( m_state.mesh.is_tetrahedron( t ) ) work.push_back( { t, m_state.mesh.tr().tet( t ).v } );
        std::size_t regions = 0;
        for ( std::size_t k = 0; k < 2 * m_state.options.max_rounds; ++k )
        {
            const std::vector<candidate> pending = candidates( work );
            regions = m_runner.region_count( pending.size(), regions );
            if ( regions < 2 ) break;
            auto next = run_round( pending, regions );
            if ( !next ) return std::unexpected( next.error() );
            work = std::move( *next );
        }
        region_part rest;
        for ( const queued_tetrahedron& q : work ) refine( q, m_steps, rest );
        m_steps.queue().clear();
        return m_steps.counts().interior_points - before;
    }

    std::optional<protection_pass::target> protection_pass::target_of( const queued_tetrahedron& q,
                                                                       const radius_map* radii ) const
    {
        if ( !m_state.is_current( q ) || m_state.too_large( q.id ) || !m_state.is_bad( q.id ) ) return std::nullopt;
        target to{ {}, 0 };
        for ( const index_t v : q.v )
        {
            to.radius = std::max( to.radius, m_vertices.radius( v ) );
            for ( const radius_map* known : { &m_radii, radii } )
                if ( known != nullptr )
                    if ( const auto it = known->find( v ); it != known->end() )
                        to.radius = std::max( to.radius, it->second );
        }
        if ( !( to.radius > 0 ) ) return std::nullopt; // not near a region
        to.center = m_state.circumcenter( q.v );
        if ( m_state.protection.contains( to.center ) ) return std::nullopt;
        if ( length( sub( to.center, m_state.mesh.position( q.v[ 0 ] ) ) ) < guard_radius_ratio * to.radius )
            return std::nullopt;
        return to;
    }

    std::vector<candidate> protection_pass::candidates( const std::vector<queued_tetrahedron>& work ) const
    {
        const auto parts = support::map_chunks<std::vector<candidate>>(
            work.size(), 1024, m_state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                std::vector<candidate> part;
                for ( std::size_t j = begin; j < end; ++j )
                    if ( const auto to = target_of( work[ j ], nullptr ) )
                        part.push_back( { .tetrahedron = work[ j ], .center = to->center, .order = j } );
                return part;
            } );
        std::vector<candidate> all;
        for ( const auto& part : parts ) all.insert( all.end(), part.begin(), part.end() );
        return all;
    }

    void protection_pass::refine( const queued_tetrahedron& q, refinement_steps& steps, region_part& part ) const
    {
        steps.queue().push( q );
        while ( const auto next = steps.queue().pop_tetrahedron() )
        {
            const auto to = target_of( *next, &part.radii );
            if ( !to ) continue;
            if ( steps.budget_left() == 0 )
            {
                part.left.push_back( *next );
                continue;
            }
            const index_t p = steps.insert_unhindered( to->center, next->id );
            if ( p != invalid_index )
                part.radii.emplace( p, to->radius );
            else if ( steps.take_deferral() != deferral::none )
                part.left.push_back( *next );
        }
        steps.queue().clear_constraints();
    }

    result<std::vector<queued_tetrahedron>> protection_pass::run_round( const std::vector<candidate>& pending,
                                                                        std::size_t regions )
    {
        std::vector<region_part> parts( regions );
        const auto left = m_rounds.run( pending, regions, m_steps.budget_left(),
                                        [ & ]( std::size_t k, refinement_steps& steps, const candidate& c )
                                        {
                                            refine( c.tetrahedron, steps, parts[ k ] );
                                            return result<void>();
                                        } );
        if ( !left ) return std::unexpected( left.error() );
        std::vector<queued_tetrahedron> next;
        for ( const candidate& c : left->retry ) next.push_back( c.tetrahedron );
        for ( const region_part& part : parts )
        {
            next.insert( next.end(), part.left.begin(), part.left.end() );
            m_radii.insert( part.radii.begin(), part.radii.end() );
        }
        // From the flips after the round.
        const std::deque<queued_tetrahedron> created = m_steps.queue().take_tetrahedra();
        next.insert( next.end(), created.begin(), created.end() );
        m_steps.queue().clear();
        return next;
    }
} // namespace tetramesh::refine
