#pragma once
// The pass after the main loop of the refinement: inserts the circumcenters of bad
// tetrahedra near small input angles and narrow triangles, if they lie outside the
// protection regions, are not too close to other points and split no constraint. As no
// constraint is split, this ends.

#include "tetramesh/refine/candidate_rounds.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_steps.hpp"
#include "tetramesh/refine/region_runner.hpp"

#include <cstddef>
#include <optional>
#include <unordered_map>
#include <vector>

namespace tetramesh::refine
{
    class protection_pass
    {
    public:
        protection_pass( const refinement_state& state, refinement_steps& steps, region_runner& runner )
            : m_state( state ), m_steps( steps ), m_runner( runner ), m_rounds( state, runner, { .interior = 1 } ),
              m_vertices( state.mesh, state.protection )
        {
        }

        /// Returns the number of points.
        [[nodiscard]] result<std::size_t> run();

    private:
        struct target
        {
            vec center;
            double radius; ///< of the largest region near the tetrahedron
        };
        // Radius of the largest region that a new point lies near.
        using radius_map = std::unordered_map<index_t, double>;
        // What a region of a round found out.
        struct region_part
        {
            radius_map radii;
            std::vector<queued_tetrahedron> left; ///< for the next round
        };

        // Nothing if the tetrahedron is good enough, or not to be refined here. radii: those
        // of the region, or nullptr.
        std::optional<target> target_of( const queued_tetrahedron& q, const radius_map* radii ) const;
        std::vector<candidate> candidates( const std::vector<queued_tetrahedron>& work ) const;
        // Refines q, then the tetrahedra that this creates.
        void refine( const queued_tetrahedron& q, refinement_steps& steps, region_part& part ) const;
        // Returns the tetrahedra for the next round.
        [[nodiscard]] result<std::vector<queued_tetrahedron>> run_round( const std::vector<candidate>& pending,
                                                                         std::size_t regions );

        const refinement_state& m_state;
        refinement_steps& m_steps;
        region_runner& m_runner;
        candidate_rounds m_rounds;
        vertex_protection m_vertices;
        radius_map m_radii;
    };
} // namespace tetramesh::refine
