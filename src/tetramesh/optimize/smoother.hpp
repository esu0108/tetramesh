#pragma once
// Improves tetrahedra by moving their vertices. A point on the surface moves only along its
// segment or in its triangle, so the surface is kept exactly.

#include "tetramesh/optimize/improvement_context.hpp"

#include <optional>
#include <vector>

namespace tetramesh::optimize
{
    class smoother
    {
    public:
        explicit smoother( improvement_context& context )
            : m_context( context ), m_mesh( context.mesh ), m_constraints( context.constraints ),
              m_measure( context.measure )
        {
        }

        /// Moves the first vertex of t for which that improves the worst quality around it.
        bool smooth( index_t t );

    private:
        struct boundary_chart;
        struct star_member
        {
            double quality; ///< before the move
            index_t t;
            std::array<vec, 4> corners; ///< with the vertex where star_quality() put it
            std::size_t moving;         ///< the corner at that vertex
        };

        bool movable( index_t v ) const;
        bool smooth_vertex( index_t v );
        bool smooth_interior( index_t v );
        bool smooth_on_boundary( index_t v );
        // Fills m_star and m_unmeshed; false if v cannot be moved.
        bool interior_star( index_t v );
        bool boundary_star( index_t v );
        std::optional<boundary_chart> chart_of( index_t v ) const;
        std::optional<boundary_chart> segment_chart_of( index_t v ) const;
        // The centroid of the neighbors, and the apex that makes the worst tetrahedron
        // regular.
        std::vector<vec> smoothing_targets( index_t v ) const;
        // Fills m_rated, with the worst at the front.
        void rate_star( index_t v );
        // Worst quality with v at p; -1 if the limits do not allow it. Exact only above
        // the cutoff.
        double star_quality( const vec& p, double cutoff );
        // Whether all tetrahedra of the star are positive in exact arithmetic.
        bool star_is_positive() const;

        improvement_context& m_context;
        working_mesh& m_mesh;
        const constraint_table& m_constraints;
        const quality_measure& m_measure;
        // The tetrahedra around the vertex being smoothed: in the mesh, and outside it. The
        // latter must stay valid too.
        std::vector<index_t> m_star, m_unmeshed;
        /// m_star with its qualities. star_quality() moves the one that ended it to the front:
        /// that one often rules out the next position too.
        std::vector<star_member> m_rated;
        std::optional<limit_budget> m_allowed; ///< for m_star, once needed
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::optimize
