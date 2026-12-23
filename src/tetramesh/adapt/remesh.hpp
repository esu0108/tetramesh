#pragma once
// What refine_mesh, coarsen_mesh and adapt_anisotropic share.

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>

#include "tetramesh/adapt/tet_locator.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/improvement.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

namespace tetramesh::remesh
{
    [[nodiscard]] error invalid( const std::string& who, std::string what );

    /// The internal state of a generated mesh. Tetrahedron t of the mesh is slot t of the
    /// triangulation.
    struct domain_state
    {
        std::optional<delaunay::triangulation> tr;
        editing::face_map constraint_faces;
        editing::edge_map constraint_edges;
        std::vector<char> meshed;         ///< per tetrahedron slot
        std::vector<std::int32_t> region; ///< per tetrahedron slot

        bool merged = false;                                       ///< with merged coplanar groups
        std::span<const index_t> triangles;                        ///< what was meshed: the input or its merged groups
        std::vector<index_t> triangle_facets;                      ///< facet of each triangle (empty: each its own)
        std::vector<std::int32_t> facet_ids;                       ///< surface id per facet (may be empty)
        std::unordered_map<std::uint64_t, index_t> given_segments; ///< edge key -> first input segment
        std::vector<index_t> segment_list;                         ///< their vertex pairs
        bool uncovered = false;                                    ///< part of the input is not in the given mesh

        [[nodiscard]] editing::working_mesh mesh()
        {
            return { *tr, constraint_faces, constraint_edges, meshed, region };
        }
    };

    [[nodiscard]] result<domain_state> rebuild( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads,
                                                const std::string& who );

    /// `field` together with a size per tetrahedron of the given mesh.
    [[nodiscard]] size_field with_element_sizes( const size_field& field, std::span<const double> element_sizes,
                                                 const std::shared_ptr<tet_locator>& locator );

    /// The stages of the functions that change a mesh; `stage` is the main one.
    [[nodiscard]] support::run_monitor::stages stages( progress_stage stage, const optimization_options& optimization );

    void add( coarsening_statistics& total, const coarsening_statistics& pass );

    /// Builds and checks the output. Leaves ds empty.
    [[nodiscard]] result<adapt_result<generate_statistics>>
    finish( domain_state& ds, const tet_mesh& mesh, const surface_mesh_view& input, const tet_locator& locator,
            unsigned threads, const std::string& who, const detail::improvement& improved );
} // namespace tetramesh::remesh
