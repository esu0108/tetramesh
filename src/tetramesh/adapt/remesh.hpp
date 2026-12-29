#pragma once
// What refine_mesh, coarsen_mesh and adapt_anisotropic share.

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>

#include "tetramesh/adapt/tet_locator.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/improvement.hpp"
#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace tetramesh::remesh
{
    /// The internal state of a generated mesh. Its tetrahedron t is slot t of the triangulation.
    struct domain_state
    {
        editing::constrained_mesh mesh;
        detail::meshed_surface surface;
        bool uncovered = false; ///< part of the input is not in the given mesh
    };

    [[nodiscard]] result<domain_state> rebuild( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads,
                                                const std::string& who );

    /// `field` together with a size per tetrahedron of the given mesh.
    [[nodiscard]] size_field with_element_sizes( const size_field& field, std::span<const double> element_sizes,
                                                 const std::shared_ptr<tet_locator>& locator );

    /// The stages of the functions that change a mesh; `stage` is the main one.
    [[nodiscard]] support::run_monitor::stages stages( progress_stage stage, const optimization_options& optimization );

    void add( coarsening_statistics& total, const coarsening_statistics& pass );

    /// Builds and checks the output.
    [[nodiscard]] result<adapt_result<generate_statistics>> finish( domain_state ds, const tet_locator& locator,
                                                                    unsigned threads, const std::string& who,
                                                                    const detail::improvement& improved );
} // namespace tetramesh::remesh
