#pragma once

#include <tetramesh/index.hpp>
#include <tetramesh/progress.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/size_field.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh
{
    /// The connected space containing the point becomes a region with this id.
    struct region_seed
    {
        std::array<double, 3> point;
        std::int32_t region_id;
    };

    struct refinement_options
    {
        /// Largest circumradius / shortest edge of a tetrahedron (0: no limit). The
        /// optimization goes up to twice as far to remove flat tetrahedra.
        double max_radius_edge_ratio = 2.0;
        /// Tetrahedra whose longest edge exceeds the size at their centroid, or that of a
        /// ball, box or patch they meet, are split.
        size_field size;
        /// Upper bound on inserted points (0: estimated from the input and the size).
        /// Reported in statistics.refinement.point_budget.
        std::size_t max_points = 0;
        /// Spatial regions worked on in parallel (0: automatic, 1: sequential). The
        /// output depends on this value, but not on generate_options::threads.
        std::size_t regions = 0;
        /// Splits made for the shape create no edge shorter than this times the local
        /// feature size of the input (0: off). Keeps the refinement from running away
        /// near small features.
        double feature_size_factor = 0.125;
    };

    /// Flips and smoothing that raise the worst quality.
    struct optimization_options
    {
        /// Tetrahedra with a smaller dihedral angle (degrees, in [0, 90]) are improved.
        double min_dihedral_deg = 30.0;
        std::size_t max_passes = 2;
        bool flips = true;
        bool smoothing = true;
        /// Also move added points on the input surface; they stay exactly on it.
        bool boundary_smoothing = true;
        /// Also add interior points next to poor tetrahedra with all vertices on the
        /// surface. A few new tetrahedra can slightly exceed the size, where an edge that was there
        /// before is too long for them.
        bool insertion = true;
        /// Spatial regions worked on in parallel (0: automatic, 1: sequential). The
        /// output depends on this value, but not on generate_options::threads.
        std::size_t regions = 0;
    };

    struct generate_options
    {
        /// Empty: mesh the inside of the outermost surfaces, minus the inside of surfaces
        /// nested in them. Otherwise only the spaces containing a seed are meshed.
        std::span<const region_seed> region_seeds;
        /// Not refined if empty: only the points that the input needs are added.
        std::optional<refinement_options> refinement;
        /// Not optimized if empty.
        std::optional<optimization_options> optimization;
        /// Retriangulate groups of adjacent coplanar input triangles with the same
        /// surface id, so that thin triangles in flat parts force no small angles. The
        /// boundary triangles then need not follow the edges inside a group (see
        /// tet_mesh::surface_triangles). To keep an edge in a flat part, use different surface
        /// ids or a constraint segment, or turn this off.
        bool merge_coplanar_facets = true;
        /// Repair tetrahedra that are inverted by the rounding of the output coordinates.
        /// What remains is counted in statistics.rounding.inverted_after.
        bool repair_rounding = true;
        /// Accept a piecewise linear complex: surfaces may be open and may meet at edges
        /// of three or more triangles. Every input triangle becomes a part of the mesh;
        /// without seeds, it must border a meshed space.
        bool plc = false;
        /// CPU threads (0: all hardware threads). The output does not depend on it.
        unsigned threads = 0;
        /// Reports the progress, and can stop the run.
        progress_callback on_progress;
        /// For merge_coplanar_facets: triangles are coplanar if their vertices are not
        /// farther from a plane than this, relative to the longest side of the bounding box.
        /// The default allows for coordinates that were rounded to float, as in binary STL
        /// files. If that gives no valid mesh, only exactly coplanar triangles are merged.
        /// 0: always do so.
        double coplanar_tolerance = 3e-7;
    };

    enum class steiner_kind : std::uint8_t
    {
        segment,  ///< p = a + t (b - a), on input segment ab
        facet,    ///< p = a + t (b - a) + s (c - a), in input triangle abc
        interior, ///< a free point
    };

    /// A vertex added by the mesher. The formula of its kind gives the exact position;
    /// tet_mesh::coordinates has it rounded. Interior points have no a, b, c and exact
    /// coordinates.
    struct steiner_point
    {
        steiner_kind kind = steiner_kind::segment;
        index_t a = invalid_index;
        index_t b = invalid_index;
        index_t c = invalid_index;
        double t = 0;
        double s = 0;
    };

    /// Wall-clock seconds.
    struct generate_timings
    {
        double input_validation = 0;
        double delaunay = 0;
        double segment_recovery = 0;
        double facet_recovery = 0;
        double regions = 0;
        double refinement = 0;
        double optimization = 0;
        double rounding_repair = 0;
        double output = 0;
        double output_validation = 0;
        double total = 0;
    };

    struct recovery_statistics
    {
        std::size_t missing_segments = 0; ///< not in the initial Delaunay tetrahedralization
        std::size_t missing_facets = 0;   ///< not present after the recovery of the segments
        std::size_t steiner_points = 0;   ///< added for the recovery
    };

    /// Tetrahedra inverted by the rounding of the output coordinates.
    struct rounding_statistics
    {
        std::size_t inverted_before_repair = 0;
        std::size_t repair_points = 0;
        std::size_t inverted_after = 0;
    };

    struct refinement_statistics
    {
        std::size_t segment_points = 0;
        std::size_t facet_points = 0;
        std::size_t interior_points = 0;
        std::size_t rejected = 0;     ///< insertions refused by the exact checks
        std::size_t unsplittable = 0; ///< splits refused because they would be too short
        std::size_t flips = 0;
        /// Of the parallel rounds: rounds, inserted points, those of them on the surface,
        /// and candidates left to the sequential loop.
        std::size_t parallel_rounds = 0;
        std::size_t round_insertions = 0;
        std::size_t round_boundary_points = 0;
        std::size_t round_deferred = 0;
        bool budget_exhausted = false;
        std::size_t point_budget = 0; ///< the bound that applied
        /// No split makes an edge shorter than this.
        double feature_floor = 0;
        std::size_t protected_skips = 0; ///< bad tetrahedra left near small input angles
        /// points added near small input angles
        std::size_t protected_insertions = 0;
    };

    /// Dihedral angles in degrees, over all tetrahedra.
    struct optimization_statistics
    {
        std::size_t passes = 0;
        std::size_t face_removals = 0;
        std::size_t edge_removals = 0;
        std::size_t smoothed = 0;
        std::size_t boundary_smoothed = 0; ///< of them on the surface
        std::size_t insertions = 0;
        std::size_t parallel_rounds = 0;
        std::size_t round_changes = 0; ///< operations in the parallel rounds
        double min_dihedral_before = 0;
        double min_dihedral_after = 0;
    };

    struct coarsening_statistics
    {
        std::size_t passes = 0;
        std::size_t short_edges = 0;
        std::size_t removed_interior = 0;
        std::size_t removed_facet = 0;
        std::size_t removed_segment = 0;
        std::size_t rejected_boundary = 0;
        std::size_t rejected_quality = 0;
        std::size_t rejected_invalid = 0;
        std::size_t parallel_rounds = 0;
    };

    struct anisotropy_statistics
    {
        std::size_t passes = 0;
        std::size_t long_edges = 0;
        std::size_t split_interior = 0;
        std::size_t split_facet = 0;
        std::size_t split_segment = 0;
        std::size_t rejected_splits = 0;
        bool point_limit = false;
    };

    struct generate_statistics
    {
        std::size_t input_vertices = 0;
        std::size_t steiner_points = 0; ///< all added points
        std::size_t tetrahedra = 0;
        std::size_t regions = 0;
        std::size_t hole_spaces = 0; ///< connected spaces left empty
        recovery_statistics recovery;
        rounding_statistics rounding;
        refinement_statistics refinement;
        optimization_statistics optimization;
        generate_timings timings;
        /// The merging within coplanar_tolerance gave no valid mesh, and the mesh was made
        /// again with only exactly coplanar triangles merged. Flat faces that rounding tilted
        /// may then have flat tetrahedra.
        bool exact_fallback = false;
    };

    /// What the refinement left behind, for report_unmet() and visualization. Empty
    /// without refinement.
    struct mesh_diagnostics
    {
        /// Balls around acute input corners in which no tetrahedron is split for its
        /// shape.
        std::vector<index_t> protected_vertices;
        std::vector<double> protected_radii;
        /// The same around input edges with a narrow wedge, and around the long edges of
        /// narrow input triangles in smooth parts of the surface: 2 vertex ids per edge, and
        /// the radius.
        std::vector<index_t> protected_segments;
        std::vector<double> protected_segment_radii;
        /// Local feature size per vertex, if feature_size_factor > 0. At points added inside the
        /// volume it is an upper bound. Points added after the refinement have none.
        std::vector<double> feature_size;
    };

    struct tet_mesh
    {
        /// x y z per vertex: the input vertices in their order, then the added points
        /// (vertex input_vertex_count + k is steiner_points[ k ]).
        std::vector<double> coordinates;
        std::size_t input_vertex_count = 0;
        std::vector<steiner_point> steiner_points;

        /// 4 vertex ids per tetrahedron, with det[ b - a, c - a, d - a ] > 0.
        std::vector<index_t> tetrahedra;
        std::vector<std::int32_t> tetrahedron_regions;
        /// 4 per tetrahedron: the tetrahedron across the face opposite vertex i;
        /// invalid_index on the boundary.
        std::vector<index_t> neighbors;

        /// 3 vertex ids each, with the normal pointing out of their tetrahedron. Faces
        /// between two regions, and input triangles inside a region, are listed from both
        /// sides.
        std::vector<index_t> boundary_triangles;
        /// The input triangle each boundary triangle lies in; with merge_coplanar_facets,
        /// the first triangle of the coplanar group in surface_triangles.
        std::vector<index_t> boundary_triangle_sources;
        /// The tetrahedron each boundary triangle belongs to.
        std::vector<index_t> boundary_triangle_tetrahedra;
        /// The surface id of the source triangle (0 if the input has none).
        std::vector<std::int32_t> boundary_triangle_surface_ids;

        /// The edges along the constraint segments of the input: 2 vertex ids each,
        /// sorted by segment and along it.
        std::vector<index_t> segment_edges;
        /// The input segment of each of them.
        std::vector<index_t> segment_edge_sources;

        mesh_diagnostics diagnostics;

        /// The triangles meshed in place of the input triangles, the coplanar group of each
        /// of them, and the group of each input triangle. Empty without
        /// merge_coplanar_facets.
        std::vector<index_t> surface_triangles;
        std::vector<index_t> surface_triangle_groups;
        std::vector<index_t> input_triangle_groups;
        /// Largest distance of the vertices of a coplanar group from its plane. 0: the
        /// groups are exactly coplanar.
        double coplanar_tolerance = 0;
    };

    struct generate_result
    {
        tet_mesh mesh;
        generate_statistics statistics;
    };

    /// Errors: invalid_input (see validate_surface(); invalid options or seeds),
    /// numerical_failure (coordinate range), unsupported_geometry (nesting depth of 3 or
    /// more without seeds, capacity), boundary_recovery_failure, out_of_memory,
    /// cancelled, internal_error.
    [[nodiscard]] result<generate_result> generate( const surface_mesh_view& surface,
                                                    const generate_options& options = {} );
} // namespace tetramesh
