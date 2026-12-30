#include "tetramesh/optimize/optimizer.hpp"

#include "tetramesh/optimize/flipper.hpp"
#include "tetramesh/optimize/improvement_context.hpp"
#include "tetramesh/optimize/inserter.hpp"
#include "tetramesh/optimize/smoother.hpp"
#include "tetramesh/geometry/tetrahedron_shape.hpp"
#include "tetramesh/rounds/work_shares.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <numeric>
#include <span>
#include <vector>

namespace tetramesh::optimize
{
    namespace
    {
        // Improves one tetrahedron at a time, for the main loop or for a region of a round.
        class improver
        {
        public:
            improver( constrained_mesh& mesh, const optimize_options& options )
                : m_context( mesh, options ), m_flipper( m_context ), m_smoother( m_context )
            {
            }
            improver( improver& main, const rounds::round_region& region )
                : m_context( main.m_context, region ), m_flipper( m_context ), m_smoother( m_context )
            {
            }

            improvement_context& context() noexcept { return m_context; }

            bool improve( index_t t )
            {
                m_context.options.progress.advance();
                m_context.foreign = false;
                if ( !m_context.is_poor( t ) ) return false;
                if ( m_context.options.flips && m_flipper.flip( t ) ) return true;
                return m_context.options.smoothing && m_smoother.smooth( t );
            }

        private:
            improvement_context m_context;
            flipper m_flipper;
            smoother m_smoother;
        };

        class optimizer
        {
        public:
            optimizer( constrained_mesh& mesh, const optimize_options& options )
                : m_mesh( mesh ), m_options( options ), m_improver( mesh, options ), m_context( m_improver.context() )
            {
            }

            optimize_statistics run();

        private:
            // Returns the number of changes.
            std::size_t run_pass();
            // Returns the items for the next round. items: positions in the work list.
            std::vector<std::size_t> run_round( std::span<const rated_tetrahedron> work,
                                                std::span<const std::size_t> items, std::size_t regions );
            // Next to poor tetrahedra with all vertices on the surface.
            std::size_t insert_for_quality();
            // Next to each remaining inverted tetrahedron. The coordinates of interior points
            // are not rounded, so this can remove the inversion.
            std::size_t insert_for_repair();

            std::vector<rated_tetrahedron> poor_tetrahedra() const;
            // Marks the vertices of inverted tetrahedra.
            std::vector<char> vertices_to_repair() const;
            [[nodiscard]] bool is_inverted( index_t t ) const
            {
                return m_mesh.is_tetrahedron( t ) && !m_mesh.is_positive_rounded( m_mesh.tr().tet( t ).v );
            }
            // In the order of the slots.
            std::vector<index_t> inverted_tetrahedra() const;
            double min_dihedral() const;

            constrained_mesh& m_mesh;
            const optimize_options& m_options;
            improver m_improver;
            improvement_context& m_context;
            optimize_statistics m_stats;
        };

        optimize_statistics optimizer::run()
        {
            m_stats.inverted_before = inverted_tetrahedra().size();
            if ( m_options.repair_only && m_stats.inverted_before == 0 ) return m_stats;
            m_stats.min_dihedral_before = min_dihedral();
            for ( std::size_t pass = 0; pass < m_options.max_passes; ++pass )
                if ( run_pass() == 0 ) break;
            if ( m_options.repair_only )
                m_stats.repair_insertions = insert_for_repair();
            else if ( m_options.insertion )
            {
                // Where many narrow triangles meet, the second time removes what the first one left.
                constexpr int insertion_rounds = 2;
                for ( int round = 0; round < insertion_rounds; ++round )
                {
                    const std::size_t inserted = insert_for_quality();
                    if ( inserted == 0 ) break;
                    m_stats.insertions += inserted;
                    run_pass();
                }
            }
            m_stats.min_dihedral_after = min_dihedral();
            m_stats.inverted_after = inverted_tetrahedra().size();
            const operation_counts& counts = m_context.counts;
            m_stats.face_removals = counts.face_removals;
            m_stats.edge_removals = counts.edge_removals;
            m_stats.smoothed = counts.smoothed;
            m_stats.boundary_smoothed = counts.boundary_smoothed;
            return m_stats;
        }

        std::size_t optimizer::run_pass()
        {
            ++m_stats.passes;
            m_context.attempts.forget_stale( m_options.threads );
            const std::vector<rated_tetrahedron> work = poor_tetrahedra();
            m_options.progress.pass( m_stats.passes - 1 ).expect( work.size() );
            std::vector<std::size_t> pending( work.size() );
            std::iota( pending.begin(), pending.end(), std::size_t{ 0 } );
            const std::size_t before = m_stats.round_changes;
            for ( std::size_t round = 0; round < m_options.max_rounds && !m_options.repair_only; ++round )
            {
                const std::size_t regions = m_options.regions.count( pending.size(), m_mesh.tr().store().size() );
                if ( regions < 2 ) break;
                pending = run_round( work, pending, regions );
            }
            // What the rounds left, or all of it.
            std::size_t changes = m_stats.round_changes - before;
            for ( const std::size_t j : pending ) changes += m_improver.improve( work[ j ].t ) ? 1u : 0u;
            return changes;
        }

        std::vector<std::size_t> optimizer::run_round( std::span<const rated_tetrahedron> work,
                                                       std::span<const std::size_t> items, std::size_t regions )
        {
            std::vector<geometry::point3d> centers;
            centers.reserve( items.size() );
            for ( const std::size_t j : items )
            {
                const auto p = m_mesh.corners( m_mesh.tr().tet( work[ j ].t ).v );
                centers.push_back( scale( add( add( p[ 0 ], p[ 1 ] ), add( p[ 2 ], p[ 3 ] ) ), 0.25 ) );
            }
            rounds::region_round round( m_mesh, centers, regions, m_stats.parallel_rounds++, m_options.threads );
            std::vector<rounds::work_share> shares =
                rounds::share_work( round, items, centers,
                                    [ & ]( const rounds::round_region& region, std::size_t j )
                                    {
                                        return region.owns( m_mesh.tr().tet( work[ j ].t ).v );
                                    } );

            // Released slots are used again, so the need is small. An operation without slots
            // waits for the next round.
            std::vector<std::size_t> slots;
            for ( const rounds::work_share& share : shares ) slots.push_back( share.size() / 2 + 256 );
            round.begin( slots, std::vector<std::size_t>( regions, 0 ) );
            m_context.attempts.reserve( m_mesh.tr().store().size() );

            struct region_part
            {
                rounds::round_region region;
                std::unique_ptr<improver> worker;
                std::size_t changes = 0;
            };
            std::vector<region_part> parts( regions );
            round.for_each_region(
                [ & ]( std::size_t k )
                {
                    region_part& part = parts[ k ];
                    part.region = round.region( k );
                    part.worker = std::make_unique<improver>( m_improver, part.region );
                    shares[ k ].run(
                        [ & ]( std::size_t j )
                        {
                            if ( !part.worker->improve( work[ j ].t ) ) return !part.worker->context().foreign;
                            ++part.changes;
                            return true;
                        } );
                } );
            round.end();

            std::vector<const attempt_memory*> attempts;
            for ( const region_part& part : parts )
            {
                m_context.counts += part.worker->context().counts;
                attempts.push_back( &part.worker->context().attempts );
                m_stats.round_changes += part.changes;
            }
            m_context.attempts.merge( attempts, m_options.threads );
            std::vector<std::size_t> next = rounds::left_items( shares );
            std::erase_if( next,
                           [ & ]( std::size_t j )
                           {
                               return !m_mesh.is_tetrahedron( work[ j ].t );
                           } );
            return next;
        }

        std::vector<char> optimizer::vertices_to_repair() const
        {
            std::vector<char> near( m_mesh.tr().store().size(), 0 );
            for ( const index_t t : inverted_tetrahedra() )
                for ( const index_t v : m_mesh.tr().tet( t ).v ) near[ v ] = 1;
            return near;
        }

        std::vector<rated_tetrahedron> optimizer::poor_tetrahedra() const
        {
            const std::vector<char> near = m_options.repair_only ? vertices_to_repair() : std::vector<char>();
            // In the order of the slots.
            const auto parts = support::map_chunks<std::vector<rated_tetrahedron>>(
                m_mesh.tr().slot_count(), 4096, m_options.threads,
                [ & ]( std::size_t begin, std::size_t end )
                {
                    std::vector<rated_tetrahedron> part;
                    for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                    {
                        if ( !m_mesh.is_tetrahedron( t ) ) continue;
                        const auto& v = m_mesh.tr().tet( t ).v;
                        if ( m_options.repair_only && !near[ v[ 0 ] ] && !near[ v[ 1 ] ] && !near[ v[ 2 ] ] &&
                             !near[ v[ 3 ] ] )
                            continue;
                        if ( const double q = m_context.measure.quality( v ); q < m_context.threshold )
                            part.push_back( { q, t } );
                    }
                    return part;
                } );
            std::vector<rated_tetrahedron> work;
            for ( const auto& part : parts ) work.insert( work.end(), part.begin(), part.end() );
            std::sort( work.begin(), work.end() );
            return work;
        }

        std::size_t optimizer::insert_for_quality()
        {
            const auto on_surface = [ & ]( index_t v )
            {
                return !m_mesh.tr().store().is_interior( v );
            };
            std::vector<rated_tetrahedron> work = poor_tetrahedra();
            std::erase_if( work,
                           [ & ]( const rated_tetrahedron& w )
                           {
                               const auto& v = m_mesh.tr().tet( w.t ).v;
                               return !std::all_of( v.begin(), v.end(), on_surface );
                           } );
            inserter insertion( m_context );
            std::size_t inserted = 0;
            for ( const rated_tetrahedron& w : work )
            {
                m_options.progress.check();
                if ( m_context.is_poor( w.t ) && insertion.insert_improving( w.t ) ) ++inserted;
            }
            return inserted;
        }

        std::size_t optimizer::insert_for_repair()
        {
            // An insertion can invert other tetrahedra by rounding, so repeating it need not end.
            constexpr int max_rounds = 4;
            inserter insertion( m_context );
            std::size_t inserted = 0;
            for ( int round = 0; round < max_rounds; ++round )
            {
                const std::size_t before = inserted;
                for ( const index_t t : inverted_tetrahedra() )
                    if ( is_inverted( t ) && insertion.insert_near( t ) ) ++inserted;
                if ( inserted == before ) break;
            }
            return inserted;
        }

        std::vector<index_t> optimizer::inverted_tetrahedra() const
        {
            const auto parts = support::map_chunks<std::vector<index_t>>(
                m_mesh.tr().slot_count(), 4096, m_options.threads,
                [ & ]( std::size_t begin, std::size_t end )
                {
                    std::vector<index_t> part;
                    for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                        if ( is_inverted( t ) ) part.push_back( t );
                    return part;
                } );
            std::vector<index_t> all;
            for ( const auto& part : parts ) all.insert( all.end(), part.begin(), part.end() );
            return all;
        }

        double optimizer::min_dihedral() const
        {
            const std::vector<double> parts =
                support::map_chunks<double>( m_mesh.tr().slot_count(), 4096, m_options.threads,
                                             [ & ]( std::size_t begin, std::size_t end )
                                             {
                                                 geometry::smallest_dihedral smallest;
                                                 for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                                                     if ( m_mesh.is_tetrahedron( t ) )
                                                         smallest.include( m_mesh.corners( m_mesh.tr().tet( t ).v ) );
                                                 return smallest.degrees();
                                             } );
            double smallest = 180;
            for ( double x : parts ) smallest = std::min( smallest, x );
            return smallest;
        }
    } // namespace

    result<optimize_statistics> optimize( constrained_mesh& mesh, const optimize_options& options )
    {
        return optimizer( mesh, options ).run();
    }
} // namespace tetramesh::optimize
