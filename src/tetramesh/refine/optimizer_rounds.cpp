#include "tetramesh/refine/optimizer_class.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <numeric>
#include <span>
#include <vector>

namespace tetramesh::refine::optimizing
{
    std::size_t optimizer::round_threshold() const
    {
        return m_options.regions > 1 ? 16 * m_options.regions
                                     : 2 * std::max<std::size_t>( m_options.min_items_per_region, 1 );
    }

    bool optimizer::rounds_worthwhile( std::size_t items ) const
    {
        return !m_options.repair_only && m_options.regions != 1 && items >= round_threshold();
    }

    std::size_t optimizer::region_count( std::size_t items ) const
    {
        if ( m_options.regions != 0 ) return std::min<std::size_t>( m_options.regions, no_region - 1 );
        const std::size_t by_items = items / std::max<std::size_t>( m_options.min_items_per_region, 1 );
        const std::size_t by_vertices =
            m_mesh.tr.store().size() / std::max<std::size_t>( m_options.min_vertices_per_region, 1 );
        return std::clamp<std::size_t>( std::min( by_items, by_vertices ), 1, 32 );
    }

    std::size_t optimizer::parallel_pass( std::span<const work_item> work )
    {
        std::size_t changes = 0;
        std::vector<std::size_t> pending( work.size() );
        std::iota( pending.begin(), pending.end(), std::size_t{ 0 } );
        for ( std::size_t round = 0; round < m_options.max_rounds && pending.size() >= round_threshold(); ++round )
        {
            std::erase_if( pending,
                           [ & ]( std::size_t j )
                           {
                               return !m_mesh.usable( work[ j ].t );
                           } );
            const std::size_t regions = region_count( pending.size() );
            if ( regions < 2 || pending.size() < round_threshold() ) break;
            pending = run_round( work, pending, regions, changes );
        }
        // What the rounds left.
        for ( const std::size_t j : pending ) changes += process( work[ j ].t ) ? 1u : 0u;
        return changes;
    }

    struct optimizer::region_work
    {
        std::vector<std::size_t> items; // positions in the work list
        std::vector<char> owned;        // per item: owned at the start
        std::vector<std::size_t> retry; // items for the next round
        std::size_t changes = 0;
        optimizer_region region;
        std::unique_ptr<optimizer> worker;
    };

    std::vector<std::size_t> optimizer::run_round( std::span<const work_item> work, std::span<const std::size_t> items,
                                                   std::size_t regions, std::size_t& changes )
    {
        std::vector<geometry::point3d> centers;
        centers.reserve( items.size() );
        for ( const std::size_t j : items )
        {
            const auto p = m_mesh.corners( m_mesh.tr.tet( work[ j ].t ).v );
            const vec c = scale( add( add( p[ 0 ], p[ 1 ] ), add( p[ 2 ], p[ 3 ] ) ), 0.25 );
            centers.push_back( c );
        }
        region_round round( m_mesh.tr, centers, regions, m_stats.parallel_rounds++, m_options.threads );
        std::vector<region_work> parts( regions );
        for ( std::size_t k = 0; k < items.size(); ++k )
            parts[ round.region_of( centers[ k ] ) ].items.push_back( items[ k ] );

        // Released slots are used again, so the need is small. An operation without slots
        // waits for the next round.
        std::vector<std::size_t> slots;
        for ( const region_work& part : parts ) slots.push_back( part.items.size() / 2 + 256 );
        round.begin( slots, std::vector<std::size_t>( regions, 0 ) );
        m_mesh.ensure_slots();
        m_attempts.reserve( m_mesh.tr.store().size() );

        // Before anything changes.
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                region_work& part = parts[ k ];
                part.region.context = &round.context( k );
                part.region.vertex_region = &round.vertex_region();
                part.region.id = static_cast<region_id>( k );
                part.owned.reserve( part.items.size() );
                for ( const std::size_t j : part.items )
                    part.owned.push_back( part.region.owns( m_mesh.tr.tet( work[ j ].t ).v ) ? 1 : 0 );
            } );
        // The meshed tetrahedra with all four vertices in the region.
        round.for_each_region(
            [ & ]( std::size_t k )
            {
                region_work& part = parts[ k ];
                part.worker.reset( new optimizer( *this, part.region ) );
                for ( std::size_t i = 0; i < part.items.size(); ++i )
                {
                    const std::size_t j = part.items[ i ];
                    part.region.foreign = !part.owned[ i ];
                    if ( part.owned[ i ] && part.worker->process( work[ j ].t ) )
                        ++part.changes;
                    else if ( part.region.foreign )
                        part.retry.push_back( j );
                }
            } );
        round.end();

        std::vector<std::size_t> next;
        for ( const region_work& part : parts )
        {
            merge( *part.worker );
            changes += part.changes;
            m_stats.round_changes += part.changes;
            next.insert( next.end(), part.retry.begin(), part.retry.end() );
        }
        std::sort( next.begin(), next.end() ); // the order of the list
        return next;
    }

    void optimizer::merge( const optimizer& region )
    {
        m_stats.face_removals += region.m_stats.face_removals;
        m_stats.edge_removals += region.m_stats.edge_removals;
        m_stats.smoothed += region.m_stats.smoothed;
        m_stats.boundary_smoothed += region.m_stats.boundary_smoothed;
        m_attempts.merge( region.m_attempts );
    }
} // namespace tetramesh::refine::optimizing
