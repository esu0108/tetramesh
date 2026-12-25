#pragma once

#include <tetramesh/convex_volume.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh
{
    /// Selects the part of a surface inside any of the volumes, and the id to give it. The
    /// volumes must not reach other parts of the surface, such as the far side.
    struct imprint_area
    {
        std::vector<convex_volume> volumes;
        std::int32_t surface_id = 0;
    };

    struct imprint_options
    {
        /// Moves the outline of the area by up to this much onto vertices and edges of the
        /// surface that it passes closely. No gaps appear between volumes or areas
        /// that share a side. This avoids small angles, and so tetrahedra of a poor shape. On
        /// curved surfaces, use 1/4 of the shortest edge of the outline or the surface; much
        /// smaller values can make the shape worse than 0.
        double tolerance = 0;
    };

    struct imprint_result
    {
        /// The vertices of the input come first, in their order.
        surface_mesh surface;
        /// Per triangle: the triangle of the input that it is a part of.
        std::vector<index_t> triangle_sources;
    };

    /// Splits the triangles of a surface along the outlines of the areas, and gives the
    /// triangles in them their surface ids. Where areas overlap, the last one counts. The
    /// shape and the vertices of the input stay the same. The parts of a triangle are in its
    /// plane up to the rounding of double, so thin ones do not affect the mesh unless
    /// generate_options::merge_coplanar_facets is turned off.
    /// Errors: invalid_input (an index or value out of range, an area without triangles),
    /// unsupported_geometry (too many elements), out_of_memory.
    [[nodiscard]] result<imprint_result> imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                                  const imprint_options& options = {} );
} // namespace tetramesh
