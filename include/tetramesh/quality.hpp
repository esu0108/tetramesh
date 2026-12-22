#pragma once
// Quality measures from the rounded output coordinates. A tetrahedron that is not
// positively oriented has the worst value of every measure.

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh
{
    struct tetrahedron_quality
    {
        double volume = 0;
        double min_dihedral_deg = 0;
        double max_dihedral_deg = 0;
        /// Circumradius / shortest edge: 0.612 for the regular tetrahedron. Slivers can
        /// have a good value.
        double radius_edge_ratio = 0;
        /// 3 * inradius / circumradius: 1 for the regular tetrahedron, near 0 for a flat
        /// one.
        double radius_ratio = 0;
        double shortest_edge = 0;
        double longest_edge = 0;
        /// Longest edge / ( 2 sqrt( 6 ) inradius ): 1 for the regular tetrahedron, large
        /// for a flat one.
        double aspect_ratio = 0;
        /// 6 * volume.
        double jacobian = 0;
        /// Smallest over the corners of sqrt( 2 ) det[ e1, e2, e3 ] / ( |e1| |e2| |e3| ):
        /// 1 for the regular tetrahedron, at most 0 for an inverted one.
        double scaled_jacobian = 0;
    };

    [[nodiscard]] tetrahedron_quality evaluate_tetrahedron( const std::array<double, 3>& a,
                                                            const std::array<double, 3>& b,
                                                            const std::array<double, 3>& c,
                                                            const std::array<double, 3>& d );

    /// 0 (180 for max_dihedral_deg) disables a target.
    struct quality_targets
    {
        double max_radius_edge_ratio = 0;
        double min_dihedral_deg = 0;
        double max_dihedral_deg = 180;
        double min_radius_ratio = 0;
        /// A sliver has a smaller dihedral angle than this and a radius-edge ratio of at
        /// most sliver_radius_edge_ratio.
        double sliver_dihedral_deg = 10.0;
        double sliver_radius_edge_ratio = 2.0;
    };

    struct metric_summary
    {
        double min = 0;
        double max = 0;
        double mean = 0;
        index_t argmin = invalid_index;
        index_t argmax = invalid_index;
    };

    struct quality_report
    {
        std::size_t tetrahedra = 0;
        /// exact, with the rounded coordinates
        std::size_t non_positive_volume = 0;
        double total_volume = 0;
        metric_summary volume;
        metric_summary min_dihedral_deg;
        metric_summary max_dihedral_deg;
        metric_summary radius_edge_ratio;
        metric_summary radius_ratio;
        metric_summary aspect_ratio;
        metric_summary jacobian;
        metric_summary scaled_jacobian;
        /// inverted; exact, with the rounded coordinates
        std::size_t negative_jacobian = 0;
        /// flat in double precision
        std::size_t degenerate = 0;
        std::size_t slivers = 0;
        double sliver_fraction = 0;
        /// All dihedral angles, in bins of 10 degrees.
        std::array<std::size_t, 18> dihedral_histogram{};
        /// In bins of 0.1.
        std::array<std::size_t, 10> radius_ratio_histogram{};

        quality_targets targets;
        std::size_t radius_edge_violations = 0;
        std::size_t min_dihedral_violations = 0;
        std::size_t max_dihedral_violations = 0;
        std::size_t radius_ratio_violations = 0;
        std::size_t violating_tetrahedra = 0;
        std::vector<index_t> violating; ///< the first 1000
    };

    /// threads: 0 for all hardware threads. The result does not depend on it.
    [[nodiscard]] std::vector<tetrahedron_quality> evaluate_tetrahedra( const tet_mesh& mesh, unsigned threads = 0 );

    /// threads: as evaluate_tetrahedra().
    [[nodiscard]] quality_report analyze( const tet_mesh& mesh, const quality_targets& targets = {},
                                          unsigned threads = 0 );

    struct metric_change
    {
        double before = 0;
        double after = 0;
        [[nodiscard]] double difference() const noexcept { return after - before; }
    };

    struct quality_comparison
    {
        metric_change tetrahedra;
        metric_change worst_min_dihedral_deg;
        metric_change worst_max_dihedral_deg;
        metric_change worst_radius_edge_ratio;
        metric_change worst_radius_ratio;
        metric_change mean_radius_ratio;
        metric_change worst_scaled_jacobian;
        metric_change slivers;
        metric_change violating_tetrahedra;
        /// after - before
        std::array<std::int64_t, 18> dihedral_histogram_change{};
        std::array<std::int64_t, 10> radius_ratio_histogram_change{};
    };

    [[nodiscard]] quality_comparison compare( const quality_report& before, const quality_report& after );
} // namespace tetramesh
