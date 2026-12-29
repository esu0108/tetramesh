#pragma once
// What refine_mesh, coarsen_mesh and adapt_anisotropic share.

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>

#include "tetramesh/adapt/tet_locator.hpp"
#include "tetramesh/meshed_domain.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::remesh
{
    /// The domain of a generated mesh. Its tetrahedron t is slot t of the triangulation.
    [[nodiscard]] result<detail::meshed_domain> rebuild( const tet_mesh& mesh, const surface_mesh_view& input,
                                                         unsigned threads, const std::string& who );

    /// `field` together with a size per tetrahedron of the given mesh.
    [[nodiscard]] size_field with_element_sizes( const size_field& field, std::span<const double> element_sizes,
                                                 const std::shared_ptr<tet_locator>& locator );

    /// The stages of the functions that change a mesh; `stage` is the main one.
    [[nodiscard]] support::run_monitor::stages stages( progress_stage stage, const optimization_options& optimization );

    void add( coarsening_statistics& total, const coarsening_statistics& pass );

    /// For each tetrahedron of `mesh`, the one of the given mesh that contains its centroid.
    [[nodiscard]] std::vector<index_t> parents_of( const tet_mesh& mesh, const tet_locator& locator );

    /// detail::finish() with the result of the functions of adapt.hpp. locator: of the given mesh.
    template <typename Statistics>
    [[nodiscard]] result<adapt_result<Statistics>>
    finish( detail::meshed_domain domain, const tet_locator& locator, const detail::improvement_options& improvement,
            unsigned threads, const char* who, support::run_monitor& monitor )
    {
        auto built = detail::finish( std::move( domain ), improvement, threads, who, monitor );
        if ( !built ) return std::unexpected( built.error() );
        const generate_statistics& from = built->statistics;
        Statistics statistics;
        statistics.steiner_points = from.steiner_points;
        statistics.tetrahedra = from.tetrahedra;
        statistics.regions = from.regions;
        statistics.optimization = from.optimization;
        statistics.rounding = from.rounding;
        std::vector<index_t> parents = parents_of( built->mesh, locator );
        return adapt_result<Statistics>{ std::move( built->mesh ), std::move( parents ), std::move( statistics ) };
    }
} // namespace tetramesh::remesh
