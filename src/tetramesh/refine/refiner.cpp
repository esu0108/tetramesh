#include "tetramesh/refine/refiner.hpp"

#include "tetramesh/refine/point_budget.hpp"
#include "tetramesh/refine/refinement_rounds.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"

#include <algorithm>
#include <cstddef>
#include <deque>
#include <limits>
#include <optional>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        // The refinement of a whole mesh.
        class refinement
        {
        public:
            refinement( working_mesh& mesh, std::span<const index_t> triangles, const refine_options& options )
                : m_mesh( mesh ), m_state( mesh, triangles, options ), m_steps( m_state ), m_rounds( m_state, m_steps ),
                  m_triangles( triangles )
            {
            }

            result<refine_statistics> run();

        private:
            result<void> prepare();

            // Encroached subsegments, then subfacets, then bad tetrahedra, until nothing
            // is left or the budget is used.
            result<void> drain();
            // Empty if there is none, or a round is worthwhile.
            std::optional<queued_tetrahedron> next_sequential();

            // After the main loop: circumcenters for bad tetrahedra near small input
            // angles, if they lie outside the protection regions, are not too close to
            // other points and split no constraint. As no constraint is split, this ends.
            // Returns the number of points.
            static constexpr double guard_radius_ratio = 0.5;
            std::size_t refine_near_protection();

            // In the order of the slots.
            template <typename F>
            void for_each_tetrahedron( F&& f ) const
            {
                for ( index_t t = 0; t < m_mesh.tr.slot_count(); ++t )
                    if ( m_mesh.usable( t ) ) f( t );
            }

            refine_statistics finish();

            working_mesh& m_mesh;
            refinement_state m_state;
            refinement_steps m_steps;
            refinement_rounds m_rounds;
            std::span<const index_t> m_triangles;
            refine_statistics m_stats;
        };

        result<refine_statistics> refinement::run()
        {
            if ( auto r = prepare(); !r ) return r.error();
            m_steps.queue_constraints();
            for_each_tetrahedron(
                [ & ]( index_t t )
                {
                    m_steps.tetrahedra().push_back( { t, m_mesh.tr.tet( t ).v } );
                } );
            if ( auto r = drain(); !r ) return r.error();
            if ( !m_stats.budget_exhausted ) m_stats.protected_insertions = refine_near_protection();
            if ( m_stats.protected_insertions > 0 )
            {
                // The points can leave tetrahedra above the size.
                m_state.size_only = true;
                for_each_tetrahedron(
                    [ & ]( index_t t )
                    {
                        if ( m_state.too_large( t ) ) m_steps.tetrahedra().push_back( { t, m_mesh.tr.tet( t ).v } );
                    } );
                m_stats.size_after_protection_pass = m_steps.tetrahedra().size();
                if ( auto r = drain(); !r ) return r.error();
            }
            return finish();
        }

        result<void> refinement::prepare()
        {
            m_steps.ensure_slots();
            if ( auto r = m_state.init_chains(); !r ) return r;
            std::vector<index_t> all;
            for ( index_t t = 0; t < m_mesh.tr.slot_count(); ++t )
                if ( m_mesh.tr.alive( t ) && !m_mesh.tr.is_ghost( t ) ) all.push_back( t );
            m_steps.restore_delaunay( all );
            m_steps.clear_queues();
            m_state.init_limits( m_triangles );
            m_stats.point_budget =
                m_state.options.max_points != 0 ? m_state.options.max_points : default_point_budget( m_state );
            m_steps.set_budget( m_stats.point_budget );
            return {};
        }

        result<void> refinement::drain()
        {
            while ( true )
            {
                const bool tetrahedra_left =
                    !m_steps.tetrahedra().empty() || !m_rounds.sequential().empty() || m_rounds.holding();
                if ( m_steps.budget_left() == 0 )
                {
                    m_stats.budget_exhausted = m_steps.constraints_queued() || tetrahedra_left;
                    return {};
                }
                result<void> done;
                if ( m_steps.constraints_queued() )
                {
                    done = m_steps.split_next_constraint();
                }
                else if ( !tetrahedra_left )
                {
                    return {};
                }
                else if ( const auto q = next_sequential() )
                {
                    if ( m_state.is_current( *q ) && !m_steps.skipped( q->v ) && m_state.is_bad( q->id ) )
                        done = m_steps.refine_tetrahedron( q->id );
                }
                else
                {
                    done = m_rounds.run();
                }
                if ( !done ) return done;
            }
        }

        std::optional<queued_tetrahedron> refinement::next_sequential()
        {
            const bool round_worthwhile = m_rounds.worthwhile();
            if ( !round_worthwhile ) m_rounds.release_held();
            auto& queue = m_rounds.sequential().empty() ? m_steps.tetrahedra() : m_rounds.sequential();
            if ( &queue == &m_steps.tetrahedra() && round_worthwhile ) return std::nullopt;
            const queued_tetrahedron q = queue.front();
            queue.pop_front();
            return q;
        }

        std::size_t refinement::refine_near_protection()
        {
            const protection_regions& protection = m_state.protection;
            if ( protection.empty() ) return 0;
            std::size_t inserted = 0;
            std::unordered_map<index_t, double> inherited_r2;
            std::deque<queued_tetrahedron>& created = m_steps.tetrahedra();
            std::deque<queued_tetrahedron> work;
            created.clear();
            for_each_tetrahedron(
                [ & ]( index_t t )
                {
                    work.push_back( { t, m_mesh.tr.tet( t ).v } );
                } );
            while ( !work.empty() && m_steps.budget_left() > 0 )
            {
                const queued_tetrahedron q = work.front();
                work.pop_front();
                if ( !m_state.is_current( q ) || m_state.too_large( q.id ) || !m_state.is_bad( q.id ) ) continue;
                double r2 = 0;
                for ( const index_t v : q.v )
                {
                    r2 = std::max( r2, protection.largest_r2( m_mesh.position( v ) ) );
                    if ( const auto it = inherited_r2.find( v ); it != inherited_r2.end() )
                        r2 = std::max( r2, it->second );
                }
                if ( !( r2 > 0 ) ) continue; // not near a region
                const vec center = m_state.circumcenter( q.v );
                if ( protection.contains( center ) ) continue;
                const vec d = sub( center, m_mesh.position( q.v[ 0 ] ) );
                if ( dot( d, d ) < guard_radius_ratio * guard_radius_ratio * r2 ) continue;
                const index_t p = m_steps.insert_unhindered( center, q.id );
                if ( p == invalid_index ) continue;
                ++inserted;
                inherited_r2.emplace( p, r2 );
                work.insert( work.end(), created.begin(), created.end() );
                created.clear();
            }
            m_steps.clear_queues();
            return inserted;
        }

        refine_statistics refinement::finish()
        {
            const step_counts steps = m_steps.counts();
            m_stats.segment_points = steps.segment_points;
            m_stats.facet_points = steps.facet_points;
            m_stats.interior_points = steps.interior_points;
            m_stats.rejected = steps.rejected;
            m_stats.unsplittable = steps.unsplittable;
            m_stats.flips = steps.flips;
            m_stats.protected_skips = steps.protected_skips;
            m_stats.longest_edge_splits = steps.longest_edge_splits;

            const refinement_rounds::statistics& rounds = m_rounds.counts();
            m_stats.parallel_rounds = rounds.rounds;
            m_stats.round_insertions = rounds.insertions;
            m_stats.round_boundary_points = rounds.boundary_points;
            m_stats.round_deferred = rounds.deferred;

            const protection_regions& protection = m_state.protection;
            m_stats.feature_floor = m_state.floor.global();
            m_stats.protected_vertex_ids = protection.vertex_ids();
            m_stats.protected_radii = protection.vertex_radii();
            m_stats.protected_vertices = m_stats.protected_vertex_ids.size();
            m_stats.protected_segment_ids = protection.segment_ids();
            m_stats.protected_segment_radii = protection.segment_radii();
            m_stats.protected_segments = m_stats.protected_segment_radii.size();
            if ( rounds.rounds > 0 )
            {
                const std::vector<index_t> new_id = m_state.compact();
                for ( auto* ids : { &m_stats.protected_vertex_ids, &m_stats.protected_segment_ids } )
                    for ( index_t& v : *ids ) v = new_id[ v ];
            }
            if ( m_state.floor.has_local() )
            {
                m_stats.feature_size = std::move( m_state.floor.feature_size() );
                m_stats.feature_size.resize( m_mesh.tr.store().size(), std::numeric_limits<double>::infinity() );
            }
            return std::move( m_stats );
        }
    } // namespace

    result<refine_statistics> refine( working_mesh& mesh, std::span<const index_t> triangles,
                                      const refine_options& options )
    {
        return refinement( mesh, triangles, options ).run();
    }
} // namespace tetramesh::refine
