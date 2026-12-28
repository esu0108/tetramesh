#pragma once
// Runs steps of the refinement in spatial regions at the same time, and takes over their
// results.

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    class region_runner
    {
    public:
        struct statistics
        {
            std::size_t rounds = 0;
            std::size_t insertions = 0;      ///< points of every kind
            std::size_t boundary_points = 0; ///< those of them on constraints
        };

        /// Per region: room for new points of each kind, and how many may be used.
        struct reservation
        {
            std::vector<std::size_t> points; ///< of every kind
            std::vector<std::size_t> segment_points;
            std::vector<std::size_t> facet_points;
            std::vector<std::size_t> budget;
        };

        /// The work of region k, with steps of its own.
        using region_task = support::function_ref<result<void>( std::size_t k, refinement_steps& )>;

        /// steps: those of the main loop.
        region_runner( refinement_state& state, refinement_steps& steps ) : m_state( state ), m_steps( steps ) {}

        /// With fewer pieces of work than this, a round is not worth it.
        [[nodiscard]] std::size_t threshold() const { return m_state.options.regions.threshold(); }
        /// The number of regions for this much work. Less than 2: no round. previous: that of the
        /// round before, 0 for the first one.
        [[nodiscard]] std::size_t region_count( std::size_t work, std::size_t previous = 0 ) const
        {
            return m_state.options.regions.count( work, m_state.mesh.tr().store().size(), previous );
        }

        /// Prepares a round. The regions are chosen so that each contains about the same number
        /// of the places.
        [[nodiscard]] rounds::region_round open( std::span<const geometry::point3d> places, std::size_t regions );
        /// Runs the task in every region. Returns what the regions did together.
        [[nodiscard]] result<step_counts> run( rounds::region_round& round, const reservation& room, region_task task );

        [[nodiscard]] const statistics& counts() const noexcept { return m_counts; }

    private:
        struct region_part;

        refinement_state& m_state;
        refinement_steps& m_steps;
        statistics m_counts;
    };
} // namespace tetramesh::refine
