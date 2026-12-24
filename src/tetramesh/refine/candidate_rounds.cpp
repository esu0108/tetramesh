#include "tetramesh/refine/candidate_rounds.hpp"

#include "tetramesh/spatial/insertion_order.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using geometry::point3d;

    candidate_rounds::candidate_rounds( const refinement_state& state, region_runner& runner, const point_rates& rates )
        : m_state( state ), m_runner( runner ), m_rates( rates )
    {
        const geometry::point_store& store = state.mesh.tr.store();
        for ( index_t v = 0; v < store.input_count(); ++v ) m_bounds.include( store.approx( v ) );
    }

    result<candidate_rounds::leftover> candidate_rounds::run( std::span<const candidate> candidates,
                                                              std::size_t regions, std::size_t budget,
                                                              candidate_task task )
    {
        const std::vector<std::size_t> order = spatial_order( candidates );
        std::vector<point3d> centers;
        centers.reserve( order.size() );
        for ( const std::size_t j : order ) centers.push_back( candidates[ j ].center );
        rounds::region_round round = m_runner.open( centers, regions );
        std::vector<rounds::work_share> shares =
            rounds::share_work( round, order, centers,
                                [ & ]( const rounds::round_region& region, std::size_t j )
                                {
                                    const queued_tetrahedron& q = candidates[ j ].tetrahedron;
                                    return m_state.is_current( q ) && region.owns( q.v );
                                } );
        std::vector<std::vector<candidate>> sequential( regions );
        // Points beyond the circumcenters of the candidates.
        const std::size_t extra = budget > candidates.size() ? ( budget - candidates.size() ) / regions : 0;
        const auto done = m_runner.run( round, reserve( shares, extra ),
                                        [ & ]( std::size_t k, refinement_steps& steps )
                                        {
                                            result<void> status;
                                            shares[ k ].run(
                                                [ & ]( std::size_t j )
                                                {
                                                    if ( !status ) return true;
                                                    const auto finished =
                                                        work_on( candidates[ j ], k, steps, task, sequential[ k ] );
                                                    if ( !finished ) status = finished.error();
                                                    return !finished || *finished;
                                                } );
                                            return status;
                                        } );
        if ( !done ) return done.error();

        std::size_t owned = 0;
        leftover left;
        for ( std::size_t k = 0; k < regions; ++k )
        {
            owned += shares[ k ].owned();
            for ( const std::size_t j : shares[ k ].left() ) left.retry.push_back( candidates[ j ] );
            left.sequential.insert( left.sequential.end(), sequential[ k ].begin(), sequential[ k ].end() );
        }
        const auto rate = [ n = static_cast<double>( std::max<std::size_t>( owned, 1 ) ) ]( std::size_t points )
        {
            return std::min( static_cast<double>( points ) / n, 1.0 );
        };
        m_rates = { std::max( rate( done->interior_points ), 1.0 / 64 ), rate( done->segment_points ),
                    rate( done->facet_points ) };
        return left;
    }

    std::vector<std::size_t> candidate_rounds::spatial_order( std::span<const candidate> candidates ) const
    {
        struct curve_position
        {
            std::uint64_t code;
            std::size_t j;
        };
        const unsigned threads = m_state.options.threads;
        std::vector<curve_position> curve( candidates.size() );
        support::parallel_for( candidates.size(), 4096, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( std::size_t j = begin; j < end; ++j )
                                       curve[ j ] = { spatial::morton_code( candidates[ j ].center, m_bounds ), j };
                               } );
        support::parallel_sort(
            curve,
            [ & ]( const curve_position& a, const curve_position& b )
            {
                return a.code != b.code ? a.code < b.code : candidates[ a.j ].order < candidates[ b.j ].order;
            },
            threads );
        std::vector<std::size_t> order;
        order.reserve( curve.size() );
        for ( const auto& [ code, j ] : curve ) order.push_back( j );
        return order;
    }

    // A region that runs out leaves its candidates to the next round.
    region_runner::reservation candidate_rounds::reserve( std::span<const rounds::work_share> shares,
                                                          std::size_t extra ) const
    {
        const auto expected = []( double rate, std::size_t n )
        {
            return static_cast<std::size_t>( std::ceil( 1.5 * rate * static_cast<double>( n ) ) ) + 16;
        };
        region_runner::reservation room;
        for ( const rounds::work_share& share : shares )
        {
            const std::size_t n = share.owned();
            room.segment_points.push_back( expected( m_rates.segment, n ) );
            room.facet_points.push_back( expected( m_rates.facet, n ) );
            room.points.push_back( std::min( n, expected( m_rates.interior, n ) ) + room.segment_points.back() +
                                   room.facet_points.back() );
            room.budget.push_back( share.size() + extra );
        }
        return room;
    }

    result<bool> candidate_rounds::work_on( const candidate& c, std::size_t k, refinement_steps& steps,
                                            candidate_task task, std::vector<candidate>& sequential ) const
    {
        // The region itself has replaced it, and has queued what it created.
        if ( !m_state.is_current( c.tetrahedron ) ) return true;
        if ( steps.budget_left() == 0 ) return false;
        if ( auto r = task( k, steps, c ); !r ) return r.error();
        const deferral later = steps.take_deferral();
        if ( later == deferral::sequential ) sequential.push_back( c );
        // Encroached constraints first, as in the main loop.
        if ( auto r = steps.split_constraints(); !r ) return r.error();
        return later != deferral::next_round;
    }
} // namespace tetramesh::refine
