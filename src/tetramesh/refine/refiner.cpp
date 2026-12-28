#include "tetramesh/refine/refiner.hpp"

#include "tetramesh/refine/constraint_splitter.hpp"
#include "tetramesh/refine/point_budget.hpp"
#include "tetramesh/refine/protection_pass.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_runner.hpp"
#include "tetramesh/refine/tetrahedron_refiner.hpp"

#include <algorithm>
#include <limits>
#include <span>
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
            refinement( constrained_mesh& mesh, std::span<const index_t> triangles, const refine_options& options )
                : m_mesh( mesh ), m_state( mesh, triangles, options ), m_steps( m_state ), m_runner( m_state, m_steps ),
                  m_constraints( m_state, m_steps, m_runner ), m_tetrahedra( m_state, m_steps, m_runner ),
                  m_triangles( triangles )
            {
            }

            [[nodiscard]] result<refine_statistics> run();

        private:
            [[nodiscard]] result<void> prepare();

            // Encroached subsegments, then subfacets, then bad tetrahedra, until nothing
            // is left or the budget is used.
            [[nodiscard]] result<void> drain();

            // In the order of the slots.
            template <typename F>
            void for_each_tetrahedron( F&& f ) const
            {
                for ( index_t t = 0; t < m_mesh.tr().slot_count(); ++t )
                    if ( m_mesh.is_tetrahedron( t ) ) f( t );
            }

            refine_statistics finish();

            constrained_mesh& m_mesh;
            refinement_state m_state;
            refinement_steps m_steps;
            region_runner m_runner;
            constraint_splitter m_constraints;
            tetrahedron_refiner m_tetrahedra;
            std::span<const index_t> m_triangles;
            refine_statistics m_stats;
        };

        result<refine_statistics> refinement::run()
        {
            if ( auto r = prepare(); !r ) return std::unexpected( r.error() );
            m_steps.queue().push_all_constraints();
            for_each_tetrahedron(
                [ & ]( index_t t )
                {
                    m_steps.queue().push( queued_tetrahedron{ t, m_mesh.tr().tet( t ).v } );
                } );
            if ( auto r = drain(); !r ) return std::unexpected( r.error() );
            if ( !m_stats.budget_exhausted )
            {
                const auto inserted = protection_pass( m_state, m_steps, m_runner ).run();
                if ( !inserted ) return std::unexpected( inserted.error() );
                m_stats.protected_insertions = *inserted;
            }
            if ( m_stats.protected_insertions > 0 )
            {
                // The points can leave tetrahedra above the size.
                m_state.size_only = true;
                for_each_tetrahedron(
                    [ & ]( index_t t )
                    {
                        if ( m_state.too_large( t ) )
                            m_steps.queue().push( queued_tetrahedron{ t, m_mesh.tr().tet( t ).v } );
                    } );
                m_stats.size_after_protection_pass = m_steps.queue().tetrahedron_count();
                if ( auto r = drain(); !r ) return std::unexpected( r.error() );
            }
            return finish();
        }

        result<void> refinement::prepare()
        {
            m_steps.extend_point_data();
            if ( auto r = m_state.init_chains(); !r ) return r;
            std::vector<index_t> all;
            for ( index_t t = 0; t < m_mesh.tr().slot_count(); ++t )
                if ( m_mesh.tr().alive( t ) && !m_mesh.tr().is_ghost( t ) ) all.push_back( t );
            m_steps.restore_delaunay( all );
            m_steps.queue().clear();
            m_state.options.progress.check();
            m_state.init_limits( m_triangles );
            m_stats.point_budget = m_state.options.max_points;
            const support::progress_scope& progress = m_state.options.progress;
            if ( m_stats.point_budget == 0 || progress.active() )
            {
                const point_forecast forecast = forecast_points( m_state );
                if ( m_stats.point_budget == 0 ) m_stats.point_budget = forecast.limit;
                progress.estimate( std::min( forecast.expected, static_cast<double>( m_stats.point_budget ) ) );
            }
            m_steps.set_budget( m_stats.point_budget );
            return {};
        }

        result<void> refinement::drain()
        {
            while ( !m_constraints.empty() || !m_tetrahedra.empty() )
            {
                m_state.options.progress.check();
                if ( m_steps.budget_left() == 0 )
                {
                    m_stats.budget_exhausted = true;
                    break;
                }
                auto r = m_constraints.empty() ? m_tetrahedra.advance() : m_constraints.advance();
                if ( !r ) return r;
            }
            return {};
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

            const region_runner::statistics& rounds = m_runner.counts();
            m_stats.parallel_rounds = rounds.rounds;
            m_stats.round_insertions = rounds.insertions;
            m_stats.round_boundary_points = rounds.boundary_points;
            m_stats.round_deferred = m_tetrahedra.deferred();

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
                m_stats.feature_size.resize( m_mesh.tr().store().size(), std::numeric_limits<double>::infinity() );
            }
            return std::move( m_stats );
        }
    } // namespace

    result<refine_statistics> refine( constrained_mesh& mesh, std::span<const index_t> triangles,
                                      const refine_options& options )
    {
        return refinement( mesh, triangles, options ).run();
    }
} // namespace tetramesh::refine
