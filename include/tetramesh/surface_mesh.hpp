#pragma once

#include <tetramesh/index.hpp>

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh
{
    /// Non-owning view of a triangle surface.
    struct surface_mesh_view
    {
        /// x y z per vertex
        std::span<const double> coordinates;
        /// 3 vertex ids per triangle
        std::span<const index_t> triangles;
        /// One id per triangle, passed on to the boundary triangles of the mesh. Empty:
        /// all 0.
        std::span<const std::int32_t> surface_ids = {};
        /// 2 vertex ids per constraint segment: edges the mesh must contain besides those
        /// of the triangles. They may meet triangles and each other only at vertices.
        std::span<const index_t> segments = {};
    };

    /// What reading a file changed.
    struct surface_read_info
    {
        /// Corners with equal coordinates (STL).
        std::size_t merged_vertices = 0;
        /// Faces with more than three corners, split into fans.
        std::size_t triangulated_polygons = 0;
        /// Skipped elements (OBJ points).
        std::size_t ignored_elements = 0;
    };

    /// Owning triangle surface.
    struct surface_mesh
    {
        std::vector<double> coordinates;
        std::vector<index_t> triangles;
        /// From OBJ groups or STL solids, if there are several.
        std::vector<std::int32_t> surface_ids;
        /// From OBJ lines.
        std::vector<index_t> segments;
        surface_read_info info;

        [[nodiscard]] surface_mesh_view view() const noexcept
        {
            return { coordinates, triangles, surface_ids, segments };
        }
    };
} // namespace tetramesh
