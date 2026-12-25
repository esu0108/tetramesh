#pragma once

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/surface/outline.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::surface
{
    /// Marks the parts of a surface in outlines. Corners and sides of the outlines move by up to
    /// the tolerance onto vertices and edges of the surface; what outlines have in common moves
    /// in the same way, so nothing is left between them.
    class outline_marker
    {
    public:
        /// avoided: common corners that nothing else moves onto.
        outline_marker( split_surface& surface, double tolerance, std::set<index_t> avoided = {} )
            : m_surface( surface ), m_avoided( std::move( avoided ) ), m_rounding( 4 * surface.rounding() ),
              m_tolerance( std::max( tolerance, m_rounding ) )
        {
        }

        /// Splits the triangles along the outlines, and gives those in them the surface id.
        /// Returns their number.
        std::size_t mark( std::span<const outline> outlines, std::int32_t surface_id );

        /// The vertices of the common corners so far.
        [[nodiscard]] const std::unordered_map<index_t, index_t>& common_corners() const noexcept { return m_common; }

    private:
        using polygons = std::vector<std::vector<index_t>>;

        void place_corners( const outline& o, corner_place place, polygons& vertices );

        // These return the vertex, which can be up to the tolerance away.
        [[nodiscard]] index_t vertex_at( index_t source, const outline_corner& c );
        [[nodiscard]] index_t vertex_on_edge( index_t source, std::size_t input_edge, const geometry::point3d& p );
        [[nodiscard]] index_t vertex_inside( index_t source, const triangle_position& at );

        struct edge
        {
            index_t a;
            index_t b;
        };
        [[nodiscard]] index_t split( const edge& e, const geometry::point3d& p );
        // The nearest one within the distance.
        template <class Filter>
        [[nodiscard]] std::optional<index_t> nearest_vertex( index_t source, const geometry::point3d& p,
                                                             Filter&& filter ) const;
        template <class Filter>
        [[nodiscard]] std::optional<edge> nearest_edge( index_t source, const geometry::point3d& p, double distance,
                                                        Filter&& filter ) const;
        [[nodiscard]] index_t part_around( index_t source, const triangle_position& at ) const;

        // Connects the corners, through the vertices within the tolerance of the sides.
        // Returns all vertices of the outline in order.
        [[nodiscard]] std::vector<index_t> connect( index_t source, const outline_loop& loop,
                                                    const std::vector<index_t>& vertices );
        // The same for wu, in the other order.
        [[nodiscard]] std::vector<index_t> path_between( index_t source, index_t u, index_t w );
        [[nodiscard]] std::vector<index_t> vertices_between( index_t source, index_t u, index_t w ) const;
        [[nodiscard]] bool contains_center( index_t source, const polygons& outline, index_t t ) const;

        // Whether something at this distance (squared) from the vertex may move onto it.
        [[nodiscard]] bool can_move_onto( index_t v, double distance2 ) const;

        split_surface& m_surface;
        std::set<index_t> m_avoided;
        std::set<index_t> m_avoided_vertices;
        double m_rounding;
        double m_tolerance;
        // For outlines with common parts.
        std::unordered_map<index_t, index_t> m_common;                          // corner -> vertex
        std::map<std::pair<index_t, index_t>, std::vector<index_t>> m_paths; // from the smaller vertex
    };
} // namespace tetramesh::surface
