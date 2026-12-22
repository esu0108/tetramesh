#pragma once
// Exact point location.

#include "tetramesh/geometry/point.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstdint>
#include <span>

namespace tetramesh::geometry
{
    /// `support`: bit i is set iff the barycentric coordinate of vertex i is not zero, so
    /// the set bits are the vertices of the smallest face containing the point. 0
    /// outside.
    struct simplex_location
    {
        bool inside{ false }; ///< inside or on the boundary
        std::uint8_t support{ 0 };

        [[nodiscard]] int dimension_of_face() const noexcept; ///< -1 outside
        [[nodiscard]] bool strictly_inside( int vertex_count ) const noexcept
        {
            return inside && support == static_cast<std::uint8_t>( ( 1u << vertex_count ) - 1u );
        }
    };

    [[nodiscard]] simplex_location locate_in_triangle( const point2d& p, const point2d& a, const point2d& b,
                                                       const point2d& c );

    /// a, b, c must not be collinear.
    [[nodiscard]] simplex_location locate_in_triangle( const point3d& p, const point3d& a, const point3d& b,
                                                       const point3d& c );

    [[nodiscard]] simplex_location locate_in_tetrahedron( const point3d& p, const point3d& a, const point3d& b,
                                                          const point3d& c, const point3d& d );

    enum class polyhedron_location : std::uint8_t
    {
        outside,
        inside,
        on_boundary,
        /// Every probe met an edge or a vertex; not expected.
        undetermined,
    };

    /// By counting the crossings of a segment to the outside, in O( triangles ). The
    /// surface must be closed, without degenerate triangles.
    [[nodiscard]] polyhedron_location locate_in_polyhedron( const point3d& p, std::span<const point3d> vertices,
                                                            std::span<const std::array<index_t, 3>> triangles );

    namespace detail
    {
        struct polyhedron_probe_result
        {
            polyhedron_location location;
            int probes_used; ///< 0: decided without a probe
        };
        /// With given ends of the probes, which must be outside the bounding box. For
        /// tests.
        [[nodiscard]] polyhedron_probe_result
        locate_in_polyhedron_with_probes( const point3d& p, std::span<const point3d> vertices,
                                          std::span<const std::array<index_t, 3>> triangles,
                                          std::span<const point3d> probes );
    } // namespace detail
} // namespace tetramesh::geometry
