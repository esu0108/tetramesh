#pragma once
// What triangles have in common, where they meet.

#include "tetramesh/arrangement/vertex_pool.hpp"
#include "tetramesh/arrangement/working_surface.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh::arrangement
{
    /// Collects the points and segments that split triangles where they meet others. Whatever is
    /// within the distance of the pool counts as common.
    class common_parts
    {
    public:
        common_parts( working_surface& s, vertex_pool& pool );

        void add( index_t t, index_t other );

        /// Per triangle, for split_triangles(); equal ends: a point.
        [[nodiscard]] const std::vector<std::vector<std::array<index_t, 2>>>& segments() const { return m_segments; }

    private:
        using index_pair = std::array<index_t, 2>;
        // Of the corners of a triangle over the plane of another one; 0 within the distance.
        using heights = std::array<double, 3>;

        [[nodiscard]] const geometry::point3d& at( index_t v ) const { return m_surface.points[ v ]; }
        [[nodiscard]] heights heights_over( const triple& plane, const triple& t ) const;
        [[nodiscard]] bool is_on( const geometry::point3d& p, const triple& t ) const;
        [[nodiscard]] bool is_on( const geometry::point3d& p, const index_pair& e ) const;
        [[nodiscard]] double limit2() const { return m_pool.distance() * m_pool.distance(); }

        // The parts of the edges of b in the triangle a, in one plane.
        void add_edges( index_t t, const triple& a, const triple& b );
        void add_vertices( const triple& a, const triple& b, std::vector<index_t>& out ) const;
        // Where the edges of a go through b.
        void add_crossings( const triple& a, const heights& h, const triple& b, std::vector<index_t>& out );
        // Where two edges come nearest, if they meet there and are not parallel.
        void add_meeting( index_pair e, index_pair f, std::vector<index_t>& out );
        // Between the points farthest from each other.
        void add_segment( index_t t, const std::vector<index_t>& points );

        working_surface& m_surface;
        vertex_pool& m_pool;
        std::vector<std::vector<index_pair>> m_segments;
    };
} // namespace tetramesh::arrangement
