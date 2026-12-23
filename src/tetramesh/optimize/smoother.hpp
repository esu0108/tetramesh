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
        // Fills m_rated.
        void rate_star();
        // Orders m_rated and m_star so that star_quality() can stop early.
        void sort_worst_first();
        // Worst quality with v at p; -1 if the limits do not allow it. Exact only above
        // the cutoff.
        double star_quality( index_t v, const vec& p, double cutoff );
        // Whether all tetrahedra of the star are positive in exact arithmetic.
        bool star_is_positive() const;

        improvement_context& m_context;
        working_mesh& m_mesh;
        const constraint_table& m_constraints;
        const quality_measure& m_measure;
        // The tetrahedra around the vertex being smoothed: in the mesh, and outside it. The
        // latter must stay valid too.
        std::vector<index_t> m_star, m_unmeshed;
        std::vector<rated_tetrahedron> m_rated; ///< the qualities of m_star
        std::optional<limit_budget> m_budget;   ///< of m_star, once needed
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::optimize
