#pragma once
// A surface whose triangles can be split and rearranged within the triangles of the input.
//
// Every new vertex is kept as a position in an input triangle or on an input edge, as a
// multiple of 2^-25 of its sides. So orientations within a triangle are exact, and the parts on
// both sides of an edge fit together. The coordinates are rounded: the parts of a triangle that
// is not parallel to an axis can be slightly off its plane.

#include "tetramesh/geometry/point.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <unordered_set>
#include <variant>
#include <vector>

namespace tetramesh::surface
{
    /// b * t + c * s in an input triangle a b c, in units of 2^-25.
    struct triangle_position
    {
        std::int64_t t = 0;
        std::int64_t s = 0;
    };

    /// Positive if a, b and c are in the order of the input triangle.
    [[nodiscard]] std::int64_t orientation( const triangle_position& a, const triangle_position& b,
                                            const triangle_position& c );

    /// The edges of the input triangle that the position is on. Edge i is from corner i to
    /// corner i + 1.
    [[nodiscard]] std::array<bool, 3> input_edges_at( const triangle_position& at );

    class split_surface
    {
    public:
        using triangle = std::array<index_t, 3>;

        /// coplanar_tolerance: as in generate_options, for separates().
        /// The coordinates must be finite and the indices in range. This and the splits throw
        /// std::length_error for too many elements.
        split_surface( const surface_mesh_view& input, double coplanar_tolerance );

        /// These input triangles, in ascending order, as they were, with the surface id 0. Their
        /// places in the list become their indices.
        [[nodiscard]] split_surface unsplit_part( std::span<const index_t> sources ) const;

        /// About how far a new vertex can be from where it was wanted.
        [[nodiscard]] double rounding() const noexcept;
        [[nodiscard]] const geometry::point3d& point( index_t v ) const { return m_points[ v ]; }
        [[nodiscard]] const std::vector<triangle>& triangles() const noexcept { return m_triangles; }
        [[nodiscard]] std::size_t input_triangle_count() const noexcept { return m_input.size(); }
        [[nodiscard]] const triangle& input_triangle( index_t source ) const { return m_input[ source ]; }
        /// The triangles that an input triangle is split into.
        [[nodiscard]] const std::vector<index_t>& parts( index_t source ) const { return m_parts[ source ]; }
        /// Per triangle: the one of the input.
        [[nodiscard]] const std::vector<index_t>& sources() const noexcept { return m_sources; }
        /// Rounded; t and s as parts of 1.
        [[nodiscard]] static triangle_position position_of( double t, double s );
        [[nodiscard]] triangle_position position_in( index_t source, index_t v ) const;
        [[nodiscard]] geometry::point3d point_at( index_t source, const triangle_position& at ) const;
        /// Whether v is on the edge ab of the input, with its ends.
        [[nodiscard]] bool is_on_input_edge( index_t v, index_t a, index_t b ) const;
        /// Whether the edge pq of a triangle stays if coplanar triangles with the same id are
        /// merged.
        [[nodiscard]] bool separates( index_t p, index_t q ) const;

        /// The segments of the input are split where edges of triangles along them are.
        [[nodiscard]] surface_mesh mesh() const;

        [[nodiscard]] std::int32_t surface_id( index_t t ) const { return m_surface_ids[ t ]; }
        void set_surface_id( index_t t, std::int32_t id ) { m_surface_ids[ t ] = id; }

        /// Returns the new vertex, or nothing if the rounded one has no room on the edge.
        std::optional<index_t> split_edge( index_t p, index_t q, double share );
        /// at: inside the triangle. Returns the new vertex.
        index_t split_triangle( index_t t, const triangle_position& at );
        /// Makes uw an edge, or a chain of edges if fixed ones cross it, and fixes it.
        void connect( index_t source, index_t u, index_t w );
        /// Exchanges edges for better triangles within an input triangle. Keeps fixed ones and
        /// those between different surface ids.
        void improve( index_t source );
        void release_fixed_edges() { m_fixed_edges.clear(); }

    private:
        // Where a vertex comes from.
        struct input_vertex
        {
        };
        struct edge_point
        {
            index_t a; // < b
            index_t b;
            std::int64_t t; // from a to b
        };
        struct triangle_point
        {
            index_t source;
            triangle_position at;
        };
        using origin = std::variant<input_vertex, edge_point, triangle_point>;

        // An edge of the input, and where two vertices are on it.
        struct edge_part
        {
            index_t a;
            index_t b;
            std::int64_t p;
            std::int64_t q;
        };
        // The parts of an input triangle, for surface::connect() and surface::improve().
        class part_triangulation;

        // Within the tolerance.
        [[nodiscard]] bool are_coplanar( const triangle& t, const triangle& u ) const;
        [[nodiscard]] std::optional<edge_part> shared_edge( index_t p, index_t q ) const;
        // a < b
        [[nodiscard]] std::optional<std::int64_t> place_on_edge( index_t v, index_t a, index_t b ) const;
        [[nodiscard]] origin point_between( index_t source, index_t p, index_t q, double share ) const;
        [[nodiscard]] geometry::point3d point_of( const edge_point& x ) const;

        // invalid_index if there is none.
        [[nodiscard]] index_t part_with_edge( index_t source, index_t p, index_t q ) const;
        // The other part of the input triangle at edge pq.
        [[nodiscard]] index_t neighbor( index_t t, index_t p, index_t q ) const;
        // The corner other than p and q.
        [[nodiscard]] index_t apex( index_t t, index_t p, index_t q ) const;

        index_t add_vertex( const origin& o, const geometry::point3d& p );
        void add_triangle_like( index_t t, const triangle& corners );
        void set_corners( index_t t, const triangle& corners );
        [[nodiscard]] std::vector<index_t> split_segments() const;

        double m_largest;            ///< absolute coordinate
        double m_coplanar_tolerance; ///< a distance

        // Per input triangle.
        std::vector<triangle> m_input;
        std::vector<std::vector<index_t>> m_parts;

        std::vector<index_t> m_input_segments;

        // Per vertex. Those of the input come first.
        std::vector<origin> m_origins;
        std::vector<geometry::point3d> m_points;
        std::vector<std::vector<index_t>> m_around; // triangles

        // Per triangle.
        std::vector<triangle> m_triangles;
        std::vector<index_t> m_sources;
        std::vector<std::int32_t> m_surface_ids;

        std::unordered_set<std::uint64_t> m_fixed_edges; // edge_key
    };
} // namespace tetramesh::surface
