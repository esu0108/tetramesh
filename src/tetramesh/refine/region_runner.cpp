#include "tetramesh/refine/region_runner.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    struct region_runner::region_part
    {
        refinement_region region;
        std::unique_ptr<refinement_steps> steps;
        std::optional<error> failure;
    };

    rounds::region_round region_runner::open( std::span<const geometry::point3d> places, std::size_t regions )
    {
        return rounds::region_round( m_state.mesh.tr, places, regions, m_counts.rounds++, m_state.options.threads );
    }

    result<step_counts> region_runner::run( rounds::region_round& round, const reservation& room, region_task task )
    {
        std::vector<std::size_t> tetrahedra;
        // About 6.5 new ones per point.
        for ( const std::size_t points : room.points ) tetrahedra.push_back( 12 * points + 512 );
        round.begin( tetrahedra, room.points, room.segment_points, room.facet_points );
        m_steps.ensure_slots();

        std::vector<region_part> parts( round.count() );
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                region_part& part = parts[ k ];
                part.region.access.region = round.region( k );
                part.steps = std::make_unique<refinement_steps>( m_steps, part.region, room.budget[ k ] );
                if ( auto r = task( k, *part.steps ); !r ) part.failure = r.error();
            } );
        round.end();
        for ( const region_part& part : parts )
            if ( part.failure ) return *part.failure;

        step_counts total;
        std::vector<index_t> deferred_flips;
        for ( region_part& part : parts )
        {
            m_steps.merge( *part.steps );
            const auto& flips = part.region.access.deferred_flips;
            deferred_flips.insert( deferred_flips.end(), flips.begin(), flips.end() );
            total += part.steps->counts();
        }
        m_counts.insertions += total.points();
        m_counts.boundary_points += total.segment_points + total.facet_points;
        // Before anything else changes.
        m_steps.restore_delaunay( deferred_flips );
        return total;
    }
} // namespace tetramesh::refine
