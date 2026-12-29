#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh
{
    /// Likely reason why a tetrahedron misses a target, judged from the final mesh.
    enum class unmet_cause : std::uint8_t
    {
        budget_exhausted,
        /// Near a small input angle or a narrow input triangle, where nothing is split for its
        /// shape.
        acute_input_angle,
        /// Too small to be split further.
        feature_floor,
        /// All four vertices lie on the input surface.
        boundary_only,
        other,
    };

    inline constexpr std::size_t unmet_cause_count = 5;

    struct unmet_tetrahedron
    {
        index_t tetrahedron = invalid_index;
        bool radius_edge = false;
        bool size = false;
        bool dihedral = false;
        double radius_edge_ratio = 0;
        double size_ratio = 0; ///< longest edge / size (0 without a size)
        double min_dihedral_deg = 0;
        unmet_cause cause = unmet_cause::other;
    };

    struct unmet_report
    {
        bool all_met = true;
        std::size_t radius_edge_violations = 0;
        std::size_t size_violations = 0;
        std::size_t dihedral_violations = 0;
        /// Indexed by unmet_cause.
        std::array<std::size_t, unmet_cause_count> by_cause{};
        /// The first 1000.
        std::vector<unmet_tetrahedron> tetrahedra;
    };

    /// Checks the targets of the refinement and the optimization in `options` on a mesh generated with them.
    /// `refinement`: the statistics of the same call.
    [[nodiscard]] unmet_report report_unmet( const tet_mesh& mesh, const generate_options& options,
                                             const refinement_statistics& refinement );
} // namespace tetramesh
