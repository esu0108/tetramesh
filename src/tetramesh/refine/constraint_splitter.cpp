#include "tetramesh/refine/constraint_splitter.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    result<void> constraint_splitter::advance()
    {
        if ( region_count() > 1 ) return run_rounds();
        if ( m_left_by_rounds > 0 ) --m_left_by_rounds;
        return m_steps.split_next_constraint();
    }

    std::size_t constraint_splitter::region_count() const
    {
        const std::size_t n = m_steps.queue().constraint_count();
        if ( m_left_by_rounds > 0 || n < fewest_for_round() ) return 1;
        return m_runner.region_count( n );
    }

    std::size_t constraint_splitter::fewest_for_round() const
    {
        // Only about one queued constraint in four is encroached. The others take little time.
        constexpr std::size_t constraints_per_split = 4;
        if ( m_state.options.regions.number == 0 ) return constraints_per_split * m_runner.threshold();
        // The threshold is low if the number of regions was given. A round looks at every
        // vertex, which takes longer than a few splits in a large mesh.
        constexpr std::size_t vertices_per_constraint = 4;
        return std::max( m_runner.threshold(), m_state.mesh.tr().store().size() / vertices_per_constraint );
    }

    result<void> constraint_splitter::run_rounds()
    {
        for ( std::size_t k = 0; k < m_state.options.max_rounds; ++k )
        {
            const std::size_t regions = region_count();
            if ( regions < 2 ) break;
            if ( auto r = run_round( regions ); !r ) return r;
        }
        m_left_by_rounds = m_steps.queue().constraint_count();
        return {};
    }

    result<void> constraint_splitter::run_round( std::size_t regions )
    {
        constraint_list constraints = m_steps.queue().take_constraints();
        constraints.sort();
        const auto middle = [ & ]( const auto& vertices )
        {
            vec sum{ 0, 0, 0 };
            for ( const index_t v : vertices ) sum = add( sum, m_state.mesh.position( v ) );
            return scale( sum, 1.0 / static_cast<double>( vertices.size() ) );
        };
        std::vector<vec> places;
        places.reserve( constraints.size() );
        for ( const std::uint64_t k : constraints.edges ) places.push_back( middle( edge_vertices( k ) ) );
        for ( const triple& f : constraints.faces ) places.push_back( middle( f ) );

        rounds::region_round round = m_runner.open( places, regions );
        std::vector<constraint_list> shares( round.count() );
        auto place = places.begin();
        for ( const std::uint64_t k : constraints.edges ) shares[ round.region_of( *place++ ) ].edges.push_back( k );
        for ( const triple& f : constraints.faces ) shares[ round.region_of( *place++ ) ].faces.push_back( f );

        // Points of both kinds, and no interior points.
        region_runner::reservation room;
        for ( const constraint_list& share : shares )
        {
            const double expected = 1.5 * m_point_rate * static_cast<double>( share.size() );
            room.points.push_back(
                std::min( m_steps.budget_left() / regions, static_cast<std::size_t>( expected ) + 16 ) );
        }
        room.segment_points = room.facet_points = room.budget = room.points;
        const auto done = m_runner.run( round, room,
                                        [ & ]( std::size_t k, refinement_steps& steps )
                                        {
                                            steps.queue().push( shares[ k ] );
                                            return steps.split_constraints();
                                        } );
        if ( !done ) return std::unexpected( done.error() );
        const double rate = static_cast<double>( done->points() ) / static_cast<double>( places.size() );
        m_point_rate = std::clamp( rate, 1.0 / 64, 1.0 );
        return {};
    }
} // namespace tetramesh::refine
