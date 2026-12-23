#pragma once
// Regions where refinement for the shape would not end, or would fill the mesh with tiny
// tetrahedra: balls around acute vertices, and capsules around segments with a narrow wedge
// and around the long edges of narrow triangles. Inside, nothing is split for the shape
// alone.

#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/capsule_set.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <span>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    class protection_regions
    {
    public:
        static constexpr double acute_angle_deg = 30.0;
        static constexpr double acute_dihedral_deg = 30.0;
        // A triangle is narrow if an angle is smaller than this, and if its width is below
        // this part of the size: a small size makes the pieces of the triangle less narrow.
        static constexpr double narrow_angle_deg = 40.0;
        static constexpr double narrow_width_ratio = 0.25;
        // The radius around its long edges, as a part of its width: reaches the middle of
        // the triangle.
        static constexpr double narrow_radius_ratio = 0.5;

        protection_regions() = default;

        /// facets: facet of each triangle (empty: each its own). segments: the constraint
        /// segments given with the input (vertex pairs). size: nullptr if there is none.
        static protection_regions build( const working_mesh& mesh, std::span<const index_t> triangles,
                                         std::span<const index_t> facets, std::span<const index_t> segments,
                                         const sizing::size_evaluator* size, unsigned threads );

        [[nodiscard]] bool empty() const noexcept { return m_regions.empty(); }
        [[nodiscard]] bool contains( const vec& p ) const { return m_regions.contains( p ); }
        /// The largest radius of the regions that contain p; 0 if there are none.
        [[nodiscard]] double largest_radius( const vec& p ) const { return m_regions.largest_radius( p ); }

        // For tet_mesh::diagnostics.
        [[nodiscard]] const std::vector<index_t>& vertex_ids() const noexcept { return m_vertex_ids; }
        [[nodiscard]] const std::vector<double>& vertex_radii() const noexcept { return m_vertex_radii; }
        /// 2 input vertex ids per segment.
        [[nodiscard]] const std::vector<index_t>& segment_ids() const noexcept { return m_segment_ids; }
        [[nodiscard]] const std::vector<double>& segment_radii() const noexcept { return m_segment_radii; }

    private:
        capsule_set m_regions;
        std::vector<index_t> m_vertex_ids;
        std::vector<double> m_vertex_radii;
        std::vector<index_t> m_segment_ids;
        std::vector<double> m_segment_radii;
    };
} // namespace tetramesh::refine
