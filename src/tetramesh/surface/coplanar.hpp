#pragma once
// Groups of adjacent coplanar triangles with the same surface id, retriangulated by edge
// flips inside each group.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/index.hpp>

#include <cstdint>
#include <span>
#include <unordered_set>
#include <vector>

namespace tetramesh::surface
{
    struct coplanar_facets
    {
        std::vector<index_t> triangles;       ///< as many as the input
        std::vector<index_t> triangle_groups; ///< group of each of them
        std::vector<index_t> input_groups;    ///< group of each input triangle
        std::size_t group_count = 0;
        std::size_t flips = 0;
        /// Edges that are never flipped (edge keys).
        std::unordered_set<std::uint64_t> fixed;
    };

    /// Two triangles at an edge are in one group if they are exactly coplanar, have the
    /// same surface id and orientation, and no other triangle is at the edge. If the store
    /// has common planes, coplanar means that they make up one of them. `triangles` must then
    /// be those that the planes were found in.
    [[nodiscard]] std::vector<index_t> coplanar_groups( const geometry::point_store& store,
                                                        std::span<const index_t> triangles,
                                                        std::span<const std::int32_t> surface_ids,
                                                        std::size_t& group_count );

    [[nodiscard]] coplanar_facets retriangulate_coplanar( const geometry::point_store& store,
                                                          std::span<const index_t> triangles,
                                                          std::span<const std::int32_t> surface_ids,
                                                          std::span<const index_t> fixed_segments = {} );

    /// The first triangle of the group of each triangle.
    [[nodiscard]] std::vector<index_t> first_triangles( std::span<const index_t> triangle_groups );
    /// The surface id of each retriangulated triangle; empty if the input has none.
    [[nodiscard]] std::vector<std::int32_t> group_surface_ids( std::span<const index_t> triangle_groups,
                                                               std::span<const index_t> input_groups,
                                                               std::span<const std::int32_t> surface_ids );

    /// Edges with exactly two triangles, both in the same facet (edge keys).
    [[nodiscard]] std::unordered_set<std::uint64_t> inner_edges( std::span<const index_t> triangles,
                                                                 std::span<const index_t> facet_of );

    /// Flips edges inside the groups where the tetrahedralization has the other diagonal,
    /// so that no point is needed to recover them.
    void match_inner_edges( const delaunay::triangulation& tr, coplanar_facets& facets );
} // namespace tetramesh::surface
