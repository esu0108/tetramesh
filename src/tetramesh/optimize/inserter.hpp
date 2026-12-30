#pragma once
// Inserts interior points where flips cannot help: a flat tetrahedron between surface points
// often cannot be removed by them. The point replaces the smallest region around the
// tetrahedron that it sees. Not for parallel rounds.

#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/optimize/improvement_context.hpp"

#include <optional>
#include <vector>

namespace tetramesh::optimize
{
    class inserter
    {
    public:
        explicit inserter( improvement_context& context )
            : m_context( context ), m_mesh( context.mesh ), m_constraints( context.constraints ),
              m_measure( context.measure )
        {
        }

        /// Inserts the first point near t that is possible.
        bool insert_near( index_t t );
        /// Searches for the best point near t. Inserts it if it improves the worst quality and its
        /// edges keep the limits.
        bool insert_improving( index_t t );

    private:
        struct star_region
        {
            delaunay::cavity cavity;
            std::vector<tetrahedron_vertices> tets; ///< p joined to the boundary faces
        };
        struct rated_point
        {
            vec x;
            insertion_limits limits;
            double quality; ///< the worst of the new tetrahedra

            // Points within all limits come first, then those with new edges within them. Of others,
            // the one with the least excess leads the search to these.
            [[nodiscard]] bool is_better_than( const rated_point& other ) const;
        };
        // Nothing if x cannot be inserted, or does not improve the worst quality.
        std::optional<rated_point> rate( const vec& x, index_t t );
        std::optional<rated_point> best_candidate( index_t t );
        // Moves the point by smaller and smaller steps, as long as it gets better.
        void improve_position( rated_point& best, index_t t );

        // Points from the centroid of t, away from its input faces and toward its neighbors.
        std::vector<vec> insertion_candidates( index_t t ) const;
        // Adds the point p for a call of f( p ), and removes it again unless f returns true.
        template <typename F>
        bool with_point( const vec& x, F&& f );
        // Returns nothing if there is no such region, or if the exact checks refuse it.
        std::optional<star_region> region_seen_from( index_t p, index_t t ) const;
        // Adds the tetrahedra beyond the faces that p does not see. Empty if this does
        // not end.
        std::vector<index_t> grow_visible( index_t p, index_t t ) const;
        bool commit( index_t p, const star_region& region );

        improvement_context& m_context;
        constrained_mesh& m_mesh;
        const constraint_table& m_constraints;
        const quality_measure& m_measure;
    };
} // namespace tetramesh::optimize
