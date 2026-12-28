#pragma once
// Improves tetrahedra by replacing them with others that have the same vertices.

#include "tetramesh/optimize/improvement_context.hpp"

#include <cstddef>
#include <vector>

namespace tetramesh::optimize
{
    class flipper
    {
    public:
        explicit flipper( improvement_context& context )
            : m_context( context ), m_mesh( context.mesh ), m_constraints( context.constraints ),
              m_measure( context.measure )
        {
        }

        /// Removes a face or an edge of t, if that improves the worst quality.
        bool flip( index_t t );

    private:
        static constexpr std::size_t max_ring = 7;
        class ring_triangulation;

        /// The tetrahedra around an edge ab: number k has the vertices a, b, vertices[ k ] and
        /// vertices[ k + 1 ].
        struct edge_ring
        {
            std::vector<index_t> tets;
            std::vector<index_t> vertices; ///< in cyclic order
        };

        bool remove_face( index_t t );
        bool remove_some_edge( index_t t );
        // Replaces the tetrahedra around ab by the best triangulation of their other
        // vertices, joined to a and to b (Shewchuk's dynamic programming).
        bool remove_edge( index_t t, index_t a, index_t b );
        // Finds the ring around ab, starting at tetrahedron t. False if a constraint, another
        // region or the number of tetrahedra prevents the removal.
        bool ring_around( index_t t, index_t a, index_t b, edge_ring& ring );

        improvement_context& m_context;
        const constrained_mesh& m_mesh;
        const constraint_table& m_constraints;
        const quality_measure& m_measure;
        edge_ring m_ring; // of the edge being removed
    };
} // namespace tetramesh::optimize
