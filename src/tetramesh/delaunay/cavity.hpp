#pragma once
// Where a point can be inserted into a triangulation with constraint faces.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <vector>

namespace tetramesh::delaunay
{
    struct cavity_face
    {
        std::array<index_t, 3> face; ///< oriented toward the cavity
        index_t owner;               ///< its tetrahedron in the cavity
        /// Neither a constraint nor on the hull, and the tetrahedron beyond it is not in
        /// conflict with the point.
        bool settled = false;
    };
    /// Where a point can be inserted: the tetrahedra containing it and those in
    /// conflict with it, without crossing constraint faces (except those of its own
    /// facet, which it splits), and reduced until p sees the whole boundary. If a
    /// constraint face or the hull lies between `start` and p, `blocked` is set.
    struct cavity
    {
        bool blocked = false;
        /// A tetrahedron outside the search region is needed. Nothing else is set.
        bool foreign = false;
        std::array<index_t, 3> blocking_face{};
        std::vector<index_t> tets;
        std::vector<cavity_face> boundary;
        /// Constraint edges between p and a constraint face in the same plane whose
        /// circumcircle contains p. If they are not split before p is inserted, the mesh is
        /// not Delaunay there: the tetrahedron at the face stays.
        std::vector<std::array<index_t, 2>> edges_between;
    };
    using face_predicate = support::function_ref<bool( const std::array<index_t, 3>& )>;
    using edge_predicate = support::function_ref<bool( index_t, index_t )>;
    /// The tetrahedra that a search may enter, and a box around their vertices: a search that
    /// needs others ends sooner if it is known.
    struct search_region
    {
        triangulation::tet_predicate contains;
        geometry::bounding_box bounds = geometry::bounding_box::unbounded();
    };

    /// p is in the store but not a vertex yet. region: nullptr for all tetrahedra; it must
    /// contain `start`.
    [[nodiscard]] result<cavity> find_cavity( const triangulation& tr, index_t p, index_t start,
                                              face_predicate is_constraint, face_predicate can_cross = {},
                                              edge_predicate is_constraint_edge = {},
                                              const search_region* region = nullptr );
} // namespace tetramesh::delaunay
