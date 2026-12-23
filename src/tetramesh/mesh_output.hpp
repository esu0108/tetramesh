#pragma once
// The public output from the internal triangulation.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstdint>
#include <span>
#include <unordered_map>

namespace tetramesh::detail
{
    /// The space of a finite tetrahedron.
    using space_function = support::function_ref<editing::tetrahedron_space( index_t )>;

    /// The mesh with its boundary triangles, and the statistics that repeat its sizes.
    /// facet_ids: surface id per facet (may be empty). interior_faces: also list the
    /// constraint faces inside a region, from both sides.
    [[nodiscard]] result<generate_result>
    build_tet_mesh( const delaunay::triangulation& tr, std::span<const double> input_coordinates, space_function space,
                    const editing::face_map& constraint_faces, std::span<const std::int32_t> facet_ids,
                    bool interior_faces = false );

    /// The constraint edges on the given segments (edge key -> first input segment).
    void store_segment_edges( tet_mesh& out, const editing::edge_map& constraint_edges,
                              const std::unordered_map<std::uint64_t, index_t>& given_segments,
                              support::function_ref<bool( index_t, index_t )> on_meshed );

    /// Moves the feature sizes out of `from`.
    void store_refinement_results( refinement_statistics& to, mesh_diagnostics& diagnostics,
                                   refine::refine_statistics& from );

    void store_optimization_results( generate_statistics& to, const optimize::optimize_statistics& from,
                                     std::size_t inverted_before_repair, std::size_t rounding_repair_points );

    /// internal_error if validate_mesh() finds an issue, or if an input triangle is
    /// missing and that is not allowed. `who` starts the message.
    [[nodiscard]] result<void> check_output( const tet_mesh& out, const surface_mesh_view& input, unsigned threads,
                                             bool allow_uncovered, const char* who );

    /// The statistics shared by generate() and the functions of adapt.hpp.
    template <typename Statistics>
    void take_statistics( Statistics& to, const generate_statistics& from )
    {
        to.steiner_points = from.steiner_points;
        to.tetrahedra = from.tetrahedra;
        to.regions = from.regions;
        to.optimization = from.optimization;
        to.rounding = from.rounding;
    }
} // namespace tetramesh::detail
