#pragma once
// Parallel rounds of the refinement: when only bad tetrahedra are left, spatial regions
// refine them at the same time. What needs more than one region is tried again in the
// next round, and at last by the sequential loop.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_rounds.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    class refinement_rounds
    {
    public:
        struct statistics
        {
            std::size_t rounds = 0;
            std::size_t insertions = 0;      ///< points of every kind
            std::size_t boundary_points = 0; ///< of them on constraints
            std::size_t deferred = 0;        ///< left to the sequential loop
        };

        /// steps: those of the main loop.
        refinement_rounds( refinement_state& state, refinement_steps& steps );

        /// Enough tetrahedra are waiting.
        [[nodiscard]] bool worthwhile() const;
        /// Tetrahedra are held back for a later round.
        [[nodiscard]] bool holding() const noexcept { return !m_held.empty(); }
        /// Takes all tetrahedra from the queue of the steps.
        [[nodiscard]] result<void> run();
        /// To the sequential loop.
        void release_held();

        /// Left to the sequential loop; before the queue of the steps.
        [[nodiscard]] std::deque<queued_tetrahedron>& sequential() noexcept { return m_sequential; }
        [[nodiscard]] const statistics& counts() const noexcept { return m_counts; }

    private:
        struct candidate
        {
            queued_tetrahedron tetrahedron;
            geometry::point3d center;
            double radius = 0;       ///< of the circumsphere
            std::uint64_t order = 0; ///< in the queue
        };
        enum class role : char
        {
            dropped,    ///< gone, or no longer bad
            sequential, ///< near a small input angle, or without a finite circumcenter
            candidate,  ///< for a round
        };
        struct classified
        {
            queued_tetrahedron tetrahedron;
            role what = role::dropped;
            geometry::point3d center{};
        };
        struct region_work;

        // Fewest candidates for a round.
        [[nodiscard]] std::size_t threshold() const;
        // Small regions are not used: most cavities would cross their borders.
        [[nodiscard]] std::size_t region_count( std::size_t candidates ) const;

        [[nodiscard]] std::vector<classified> classify() const;
        // The held candidates, then those of the queue. What is no candidate goes to the
        // sequential loop.
        std::vector<candidate> gather( std::vector<classified>& batch );
        // Large candidates go first, one at a time: points inserted around them before
        // would make the mesh much finer. If there are any, the others are held back, and
        // this returns true.
        bool hold_back_for_large( const std::vector<candidate>& pending, const std::vector<classified>& batch );
        void leave_sequential( const std::vector<classified>& batch );
        // In the order of the queue.
        void leave_sequential( std::vector<candidate> candidates );

        // Returns the candidates for the next round.
        result<std::vector<candidate>> run_round( std::span<const candidate> pending, std::size_t regions,
                                                  std::vector<index_t>& deferred_flips );
        std::vector<region_work> distribute( std::span<const candidate> pending, const region_round& round ) const;
        void reserve( const std::vector<region_work>& parts, region_round& round );
        void refine_region( std::span<const candidate> pending, region_round& round, region_work& part,
                            std::size_t extra_points );
        void update_rates( const std::vector<region_work>& parts );

        refinement_state& m_state;
        refinement_steps& m_steps;
        geometry::bounding_box m_bounds; // of the points
        std::deque<queued_tetrahedron> m_sequential;
        std::vector<candidate> m_held;
        std::uint64_t m_next_order = 0;
        std::vector<std::uint32_t> m_taken; // per slot: the last run that took it
        std::uint32_t m_run = 0;
        // Points inserted per candidate in the last round.
        double m_interior_rate = 0.5;
        double m_segment_rate = 1.0 / 16;
        double m_facet_rate = 1.0 / 8;
        statistics m_counts;
    };
} // namespace tetramesh::refine
