#pragma once
// Rounds that insert the circumcenters of tetrahedra.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/region_runner.hpp"
#include "tetramesh/rounds/work_shares.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    struct candidate
    {
        queued_tetrahedron tetrahedron;
        geometry::point3d center;
        double radius = 0;       ///< of the circumsphere
        std::uint64_t order = 0; ///< decides between candidates at the same place
    };

    class candidate_rounds
    {
    public:
        /// Points expected per candidate.
        struct point_rates
        {
            double interior = 0;
            double segment = 0;
            double facet = 0;
        };
        /// What a region does with a candidate. It may defer it.
        using candidate_task = support::function_ref<result<void>( std::size_t, refinement_steps&, const candidate& )>;
        /// Candidates that a round could not finish.
        struct leftover
        {
            std::vector<candidate> retry;      ///< for another round, with other regions
            std::vector<candidate> sequential; ///< for the main loop, one after another
        };

        /// rates: an estimate for the first round. Each later round uses the rates of the one
        /// before.
        candidate_rounds( const refinement_state& state, region_runner& runner, const point_rates& rates );

        /// budget: how many points all regions together may insert.
        [[nodiscard]] result<leftover> run( std::span<const candidate> candidates, std::size_t regions,
                                            std::size_t budget, candidate_task task );

    private:
        // Along a space-filling curve.
        [[nodiscard]] std::vector<std::size_t> spatial_order( std::span<const candidate> candidates ) const;
        [[nodiscard]] region_runner::reservation reserve( std::span<const rounds::work_share> shares,
                                                          std::size_t extra ) const;
        // Returns false if the candidate is left for another round.
        [[nodiscard]] result<bool> work_on( const candidate& c, std::size_t k, refinement_steps& steps,
                                            candidate_task task, std::vector<candidate>& sequential ) const;

        const refinement_state& m_state;
        region_runner& m_runner;
        geometry::bounding_box m_bounds; // of the input points
        point_rates m_rates;
    };
} // namespace tetramesh::refine
