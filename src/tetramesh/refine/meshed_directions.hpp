#pragma once

#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <array>
#include <vector>

namespace tetramesh::refine
{
    /// The directions from a point into the tetrahedra at it that are part of the output. Farther
    /// away, a line in such a direction can still leave the output. In rounded arithmetic.
    class meshed_directions
    {
    public:
        /// None until tetrahedra are added.
        explicit meshed_directions( const vec& from ) : m_from( from ) {}
        /// Those at a vertex.
        [[nodiscard]] static meshed_directions at_vertex( const working_mesh& mesh, index_t v );

        /// Adds the tetrahedron of the point and these corners.
        void add( const vec& a, const vec& b, const vec& c );

        /// Directions along the faces count.
        [[nodiscard]] bool contain( const vec& direction ) const;

    private:
        vec m_from;
        // Per tetrahedron: the normals of the faces at the point, toward the inside. Unit length,
        // or 0 for a degenerate face.
        std::vector<std::array<vec, 3>> m_cones;
    };
} // namespace tetramesh::refine
