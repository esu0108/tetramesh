#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <cstddef>
#include <functional>

namespace tetramesh
{
    /// Symmetric positive definite 3 x 3 tensor M (xx, yy, zz, xy, yz, xz). A vector w
    /// has the length sqrt( w^T M w ); an ideal mesh has edges of length 1.
    using metric_tensor = std::array<double, 6>;

    /// The metric with the edge length sizes[ k ] along directions[ k ]. The directions
    /// are made orthonormal in their order.
    /// Errors: invalid_input (sizes not finite and positive, or directions not
    /// independent).
    [[nodiscard]] result<metric_tensor> metric_from_directions( const std::array<std::array<double, 3>, 3>& directions,
                                                                const std::array<double, 3>& sizes );

    /// The metric of the edge length h in every direction.
    [[nodiscard]] metric_tensor isotropic_metric( double h ) noexcept;

    /// Finite and positive definite.
    [[nodiscard]] bool is_metric( const metric_tensor& m ) noexcept;

    /// Length of b - a.
    [[nodiscard]] double metric_length( const metric_tensor& m, const std::array<double, 3>& a,
                                        const std::array<double, 3>& b ) noexcept;

    /// Must return valid metrics (is_metric()) and be callable from several threads at
    /// once.
    struct metric_field
    {
        std::function<metric_tensor( const std::array<double, 3>& )> function;
    };

    /// Edges are measured with the metric at their midpoint, tetrahedra with that at
    /// their centroid.
    struct metric_report
    {
        std::size_t edges = 0;
        std::size_t short_edges = 0;
        std::size_t long_edges = 0;
        double min_length = 0;
        double max_length = 0;
        double mean_length = 0;
        /// 1 for an ideal mesh, lower otherwise: exp of the mean of l - 1 for l < 1 and 1
        /// / l - 1 otherwise.
        double efficiency = 0;
        std::size_t tetrahedra = 0;
        double min_dihedral_deg = 0;
        double max_radius_edge_ratio = 0;
        double mean_radius_edge_ratio = 0;
        std::size_t below_10_deg = 0;
        /// Edges and tetrahedra left out because the metric is not valid there.
        std::size_t invalid_metrics = 0;
    };

    [[nodiscard]] metric_report analyze_metric( const tet_mesh& mesh, const metric_field& field,
                                                double min_length = 0.70710678118654752,
                                                double max_length = 1.4142135623730951 );
} // namespace tetramesh
