#pragma once
// Mesh improvement after Klingner & Shewchuk 2007: face and edge removal, smoothing and
// insertion of interior points. An operation is applied only if the worst quality of the
// tetrahedra around it improves. The quality is the smallest sine of the dihedral angles,
// or -1 if the tetrahedron is inverted by the rounding of the output coordinates.

#include "tetramesh/editing/measure.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <cstddef>

namespace tetramesh::optimize
{
    using namespace editing;

    struct optimize_options
    {
        /// Tetrahedra below it (degrees) are worked on.
        double min_dihedral_deg = 30.0;
        std::size_t max_passes = 2;
        bool flips = true;
        bool smoothing = true;
        /// Also move points along their segment or in their triangle.
        bool boundary_smoothing = true;
        /// Also add interior points next to poor tetrahedra with all vertices on the
        /// surface.
        bool insertion = true;
        /// Limit for new tetrahedra, unless the replaced ones were worse. 0: no limit.
        double max_radius_edge_ratio = 0;
        target_measure target; ///< no lengths: no size limit
        /// Improves only tetrahedra inverted by rounding, and the poor ones around them. As a last
        /// resort, points are inserted without regard to the limits.
        bool repair_only = false;
        /// 0: all hardware threads. The result does not depend on it.
        unsigned threads = 1;
        rounds::region_options regions{ .min_work = 512, .min_vertices = 4096 };
        std::size_t max_rounds = 4; ///< per pass
        support::progress_scope progress;
    };

    struct optimize_statistics
    {
        std::size_t passes = 0;
        std::size_t face_removals = 0; ///< 2-3 flips
        std::size_t edge_removals = 0; ///< including 3-2 and 4-4 flips
        std::size_t smoothed = 0;
        std::size_t boundary_smoothed = 0; ///< those of them on the surface
        std::size_t insertions = 0;
        // In degrees. 0 with repair_only if nothing is inverted.
        double min_dihedral_before = 0;
        double min_dihedral_after = 0;
        std::size_t inverted_before = 0; ///< by rounding
        std::size_t inverted_after = 0;
        std::size_t repair_insertions = 0; ///< with repair_only
        std::size_t parallel_rounds = 0;
        std::size_t round_changes = 0; ///< operations in the parallel rounds
    };

    /// Changes the mesh in place.
    [[nodiscard]] result<optimize_statistics> optimize( constrained_mesh& mesh, const optimize_options& options );
} // namespace tetramesh::optimize
