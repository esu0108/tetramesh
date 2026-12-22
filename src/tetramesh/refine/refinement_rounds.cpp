#include "tetramesh/refine/refinement_rounds.hpp"

#include "tetramesh/spatial/insertion_order.hpp"
#include "tetramesh/support/grow.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    using geometry::point3d;

    refinement_rounds::refinement_rounds( refinement_state& state, refinement_steps& steps )
        : m_state( state ), m_steps( steps )
    {
        const geometry::point_store& store = state.mesh.tr.store();
        for ( index_t v = 0; v < store.size(); ++v ) m_bounds.include( store.approx( v ) );
    }

    std::size_t refinement_rounds::threshold() const
    {
        const refine_options& o = m_state.options;
        return o.regions > 1 ? 16 * o.regions : 2 * std::max<std::size_t>( o.min_points_per_region, 1 );
    }

    bool refinement_rounds::worthwhile() const
    {
        return m_state.options.regions != 1 && m_steps.tetrahedra().size() + m_held.size() >= threshold();
    }

    std::size_t refinement_rounds::region_count( std::size_t candidates ) const
    {
        const refine_options& o = m_state.options;
        if ( o.regions != 0 ) return std::min<std::size_t>( o.regions, no_region );
        const std::size_t by_candidates = candidates / std::max<std::size_t>( o.min_points_per_region, 1 );
        const std::size_t by_vertices =
            m_state.mesh.tr.store().size() / std::max<std::size_t>( o.min_vertices_per_region, 1 );
        return std::clamp<std::size_t>( std::min( by_candidates, by_vertices ), 1, 32 );
    }

    void refinement_rounds::leave_sequential( const std::vector<classified>& batch )
    {
        for ( const classified& c : batch )
            if ( c.what == role::sequential ) m_sequential.push_back( c.tetrahedron );
    }

    void refinement_rounds::leave_sequential( std::vector<candidate> candidates )
    {
        std::sort( candidates.begin(), candidates.end(),
                   []( const candidate& a, const candidate& b )
                   {
                       return a.order < b.order;
                   } );
        for ( const candidate& c : candidates ) m_sequential.push_back( c.tetrahedron );
    }

    void refinement_rounds::release_held()
    {
        leave_sequential( std::exchange( m_held, {} ) );
    }

    result<void> refinement_rounds::run()
    {
        std::vector<classified> batch = classify();
        m_steps.tetrahedra().clear();
        std::vector<candidate> pending = gather( batch );
        const std::size_t regions = region_count( pending.size() );
        if ( pending.size() < threshold() || regions <= 1 )
        {
            leave_sequential( std::move( pending ) );
            leave_sequential( batch );
            return {};
        }
        if ( hold_back_for_large( pending, batch ) ) return {};
        leave_sequential( batch );
        std::vector<index_t> deferred_flips;
        for ( std::size_t k = 0; k < m_state.options.max_rounds && pending.size() >= threshold(); ++k )
        {
            auto next = run_round( pending, regions, deferred_flips );
            if ( !next ) return next.error();
            pending = std::move( *next );
            // Before anything else changes.
            m_steps.restore_delaunay( deferred_flips );
            deferred_flips.clear();
        }
        for ( const candidate& c : pending ) m_sequential.push_back( c.tetrahedron );
        m_counts.deferred += pending.size();
        return {};
    }

    std::vector<refinement_rounds::classified> refinement_rounds::classify() const
    {
        const auto& queue = m_steps.tetrahedra();
        std::vector<classified> batch;
        batch.reserve( queue.size() );
        for ( const queued_tetrahedron& q : queue ) batch.push_back( { q } );
        support::parallel_for(
            batch.size(), 1024, m_state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                for ( classified& c : std::span( batch ).subspan( begin, end - begin ) )
                {
                    const queued_tetrahedron& q = c.tetrahedron;
                    if ( !m_state.is_current( q ) || m_steps.skipped( q.v ) || !m_state.is_bad( q.id ) ) continue;
                    c.what = role::sequential;
                    const vec center = m_state.circumcenter( q.v );
                    if ( !geometry::is_finite( center ) || m_state.left_to_protection_pass( q.id, center ) ) continue;
                    c.what = role::candidate;
                    c.center = center;
                }
            } );
        return batch;
    }

    std::vector<refinement_rounds::candidate> refinement_rounds::gather( std::vector<classified>& batch )
    {
        support::grow_to( m_taken, m_state.mesh.tr.slot_count(), std::uint32_t{ 0 } );
        if ( ++m_run == 0 )
        {
            std::fill( m_taken.begin(), m_taken.end(), 0u );
            m_run = 1;
        }
        std::vector<candidate> pending = std::exchange( m_held, {} );
        // It may have been refined in the meantime.
        std::erase_if( pending,
                       [ & ]( const candidate& c )
                       {
                           return !m_state.is_current( c.tetrahedron ) || m_steps.skipped( c.tetrahedron.v );
                       } );
        for ( const candidate& c : pending ) m_taken[ c.tetrahedron.id ] = m_run;
        const auto held = static_cast<std::ptrdiff_t>( pending.size() );
        for ( classified& c : batch )
        {
            if ( c.what != role::candidate ) continue;
            if ( m_taken[ c.tetrahedron.id ] == m_run )
            {
                c.what = role::sequential;
                continue;
            }
            m_taken[ c.tetrahedron.id ] = m_run;
            const point3d& a = m_state.mesh.tr.store().approx( c.tetrahedron.v[ 0 ] );
            const double radius = std::hypot( a[ 0 ] - c.center[ 0 ], a[ 1 ] - c.center[ 1 ], a[ 2 ] - c.center[ 2 ] );
            pending.push_back( { c.tetrahedron, c.center, radius, m_next_order++ } );
        }
        if ( const std::size_t allowed = m_steps.budget_left(); pending.size() > allowed )
        {
            // The first ones in the order of the queue.
            std::sort( pending.begin(), pending.end(),
                       []( const candidate& a, const candidate& b )
                       {
                           return a.order < b.order;
                       } );
            leave_sequential(
                std::vector<candidate>( pending.begin() + static_cast<std::ptrdiff_t>( allowed ), pending.end() ) );
            pending.resize( allowed );
        }
        else if ( held > 0 )
        {
            const auto by_slot = []( const candidate& a, const candidate& b )
            {
                return a.tetrahedron.id < b.tetrahedron.id;
            };
            std::sort( pending.begin() + held, pending.end(), by_slot );
            std::inplace_merge( pending.begin(), pending.begin() + held, pending.end(), by_slot );
        }
        return pending;
    }

    bool refinement_rounds::hold_back_for_large( const std::vector<candidate>& pending,
                                                 const std::vector<classified>& batch )
    {
        const double ratio = m_state.options.large_candidate_ratio;
        if ( !( ratio > 0 ) ) return false;
        std::vector<double> radii;
        radii.reserve( pending.size() );
        for ( const candidate& c : pending ) radii.push_back( c.radius );
        const auto median = radii.begin() + static_cast<std::ptrdiff_t>( radii.size() / 2 );
        std::nth_element( radii.begin(), median, radii.end() );
        const double large = ratio * *median;
        std::vector<candidate> first;
        for ( const candidate& c : pending )
            if ( c.radius > large ) first.push_back( c );
        if ( first.empty() ) return false;
        for ( const candidate& c : pending )
            if ( !( c.radius > large ) ) m_held.push_back( c );
        leave_sequential( batch );
        leave_sequential( std::move( first ) );
        return true;
    }

    struct refinement_rounds::region_work
    {
        std::vector<std::size_t> work; // positions in the candidates, in curve order
        std::vector<char> owned;       // per work item: owned at the start of the round
        std::size_t owned_count = 0;
        std::vector<std::size_t> retry;      // needed another region
        std::vector<std::size_t> sequential; // need the sequential loop
        round_region region;
        std::unique_ptr<refinement_steps> steps;
        std::optional<error> failure;
    };

    result<std::vector<refinement_rounds::candidate>>
    refinement_rounds::run_round( std::span<const candidate> pending, std::size_t regions,
                                  std::vector<index_t>& deferred_flips )
    {
        std::vector<point3d> centers;
        centers.reserve( pending.size() );
        for ( const candidate& c : pending ) centers.push_back( c.center );
        region_round round( m_state.mesh.tr, centers, regions, m_counts.rounds++, m_state.options.threads );
        std::vector<region_work> parts = distribute( pending, round );
        reserve( parts, round );
        // Points beyond their circumcenters.
        const std::size_t left = m_steps.budget_left();
        const std::size_t extra = left > pending.size() ? ( left - pending.size() ) / regions : 0;
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                region_work& part = parts[ k ];
                part.region.id = static_cast<region_id>( k );
                part.region.access.region = &round.context( k );
                refine_region( pending, round, part, extra );
            } );
        round.end();
        for ( const region_work& part : parts )
            if ( part.failure ) return *part.failure;
        update_rates( parts );
        std::vector<candidate> next;
        for ( region_work& part : parts )
        {
            m_steps.merge( *part.steps );
            for ( const std::size_t j : part.retry ) next.push_back( pending[ j ] );
            for ( const std::size_t j : part.sequential ) m_sequential.push_back( pending[ j ].tetrahedron );
            const auto& flips = part.region.access.deferred;
            deferred_flips.insert( deferred_flips.end(), flips.begin(), flips.end() );
            const step_counts counts = part.steps->counts();
            m_counts.deferred += part.sequential.size();
            m_counts.insertions += counts.points();
            m_counts.boundary_points += counts.segment_points + counts.facet_points;
        }
        return next;
    }

    // The candidates of each region in curve order, and which of them it owns at the
    // start. Only those may be read later: another region may change the others at any
    // time.
    std::vector<refinement_rounds::region_work> refinement_rounds::distribute( std::span<const candidate> pending,
                                                                               const region_round& round ) const
    {
        struct curve_position
        {
            std::uint64_t code;
            std::size_t j;
        };
        std::vector<curve_position> curve;
        curve.reserve( pending.size() );
        for ( std::size_t j = 0; j < pending.size(); ++j )
            curve.push_back( { spatial::morton_code( pending[ j ].center, m_bounds ), j } );
        std::sort( curve.begin(), curve.end(),
                   [ & ]( const curve_position& a, const curve_position& b )
                   {
                       return a.code != b.code ? a.code < b.code : pending[ a.j ].order < pending[ b.j ].order;
                   } );
        std::vector<region_work> parts( round.count() );
        for ( const auto& [ code, j ] : curve ) parts[ round.region_of( pending[ j ].center ) ].work.push_back( j );
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                region_work& part = parts[ k ];
                part.owned.reserve( part.work.size() );
                for ( const std::size_t j : part.work )
                {
                    const queued_tetrahedron& q = pending[ j ].tetrahedron;
                    const bool owned = m_state.is_current( q ) && std::all_of( q.v.begin(), q.v.end(),
                                                                               [ & ]( index_t v )
                                                                               {
                                                                                   return round.vertex_region()[ v ] ==
                                                                                          static_cast<region_id>( k );
                                                                               } );
                    part.owned.push_back( owned ? 1 : 0 );
                    part.owned_count += owned ? 1 : 0;
                }
            } );
        return parts;
    }

    // Reserves ids and slots for the insertions expected from the last round. A region
    // that runs out leaves its candidates to the next round.
    void refinement_rounds::reserve( const std::vector<region_work>& parts, region_round& round )
    {
        const auto expected = []( double rate, std::size_t n )
        {
            return static_cast<std::size_t>( std::ceil( 1.5 * rate * static_cast<double>( n ) ) ) + 16;
        };
        std::vector<std::size_t> tetrahedra, points, segment_points, facet_points;
        for ( const region_work& part : parts )
        {
            const std::size_t n = part.owned_count;
            segment_points.push_back( expected( m_segment_rate, n ) );
            facet_points.push_back( expected( m_facet_rate, n ) );
            points.push_back( std::min( n, expected( m_interior_rate, n ) ) + segment_points.back() +
                              facet_points.back() );
            // About 6.5 new tetrahedra per point.
            tetrahedra.push_back( 12 * points.back() + 512 );
        }
        round.begin( tetrahedra, points, segment_points, facet_points );
        m_steps.ensure_slots();
    }

    void refinement_rounds::refine_region( std::span<const candidate> pending, region_round& round, region_work& part,
                                           std::size_t extra_points )
    {
        round_region& region = part.region;
        region.vertex_region = &round.vertex_region();
        // All finite vertices are in the region. A neighbor of an owned tetrahedron is
        // then never owned by another region.
        const auto owned = [ this, &region ]( index_t t )
        {
            const delaunay::triangulation& tr = m_state.mesh.tr;
            return tr.alive( t ) && std::all_of( tr.tet( t ).v.begin(), tr.tet( t ).v.end(),
                                                 [ & ]( index_t v )
                                                 {
                                                     return v == delaunay::infinite_vertex || region.owns( v );
                                                 } );
        };
        region.access.owned = owned;
        part.steps = std::make_unique<refinement_steps>( m_steps, region, part.work.size() + extra_points );
        refinement_steps& steps = *part.steps;
        for ( std::size_t k = 0; k < part.work.size(); ++k )
        {
            const std::size_t j = part.work[ k ];
            if ( !part.owned[ k ] )
            {
                part.retry.push_back( j );
                continue;
            }
            // Only this region has changed it since the start.
            const queued_tetrahedron& q = pending[ j ].tetrahedron;
            if ( !m_state.is_current( q ) ) continue; // replaced here; queued again
            if ( steps.budget_left() == 0 )
            {
                part.retry.push_back( j );
                continue;
            }
            region.deferred = region.sequential = false;
            auto done = steps.refine_tetrahedron( q.id );
            if ( done && region.deferred ) ( region.sequential ? part.sequential : part.retry ).push_back( j );
            // Encroached constraints first, as in the sequential loop.
            while ( done && steps.constraints_queued() )
            {
                region.deferred = region.sequential = false;
                done = steps.split_next_constraint();
            }
            if ( !done )
            {
                part.failure = done.error();
                return;
            }
        }
    }

    // For the next reservation.
    void refinement_rounds::update_rates( const std::vector<region_work>& parts )
    {
        step_counts total;
        std::size_t owned = 0;
        for ( const region_work& part : parts )
        {
            total += part.steps->counts();
            owned += part.owned_count;
        }
        const auto rate = [ n = static_cast<double>( std::max<std::size_t>( owned, 1 ) ) ]( std::size_t points )
        {
            return std::min( static_cast<double>( points ) / n, 1.0 );
        };
        m_interior_rate = std::max( rate( total.interior_points ), 1.0 / 64 );
        m_segment_rate = rate( total.segment_points );
        m_facet_rate = rate( total.facet_points );
    }
} // namespace tetramesh::refine
