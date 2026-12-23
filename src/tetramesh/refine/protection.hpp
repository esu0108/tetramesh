#pragma once
// Regions near small input angles, where refinement for the shape would not end: balls
// around acute vertices, and capsules around segments with a narrow wedge. Inside,
// nothing is split for the shape alone.

#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/refine/geometry.hpp"

#include <cstdint>
#include <span>
#include <unordered_map>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    class protection_regions
    {
    public:
        static constexpr double acute_angle_deg = 30.0;
        static constexpr double acute_dihedral_deg = 30.0;

        /// Points closer than sqrt( r2 ) to the segment c0-c1 (a ball if both are equal).
        struct region
        {
            vec c0, c1;
            double r2;
        };

        protection_regions() = default;

        /// facets: facet of each triangle (empty: each its own). segments: the constraint
        /// segments given with the input (vertex pairs).
        static protection_regions build( const working_mesh& mesh, std::span<const index_t> triangles,
                                         std::span<const index_t> facets, std::span<const index_t> segments = {},
                                         unsigned threads = 1 );

        [[nodiscard]] bool empty() const noexcept { return m_regions.empty(); }

        [[nodiscard]] bool contains( const vec& p ) const;

        /// The largest squared radius of the regions containing p; 0 if there are none.
        [[nodiscard]] double largest_r2( const vec& p ) const;

        // For tet_mesh::diagnostics.
        [[nodiscard]] const std::vector<index_t>& vertex_ids() const noexcept { return m_vertex_ids; }
        [[nodiscard]] const std::vector<double>& vertex_radii() const noexcept { return m_vertex_radii; }
        /// 2 input vertex ids per segment.
        [[nodiscard]] const std::vector<index_t>& segment_ids() const noexcept { return m_segment_ids; }
        [[nodiscard]] const std::vector<double>& segment_radii() const noexcept { return m_segment_radii; }

    private:
        // Calls f for the regions near p until it returns false.
        template <typename F>
        void for_each_at( const vec& p, F&& f ) const
        {
            if ( m_regions.empty() ) return;
            for ( std::uint32_t i : m_everywhere )
                if ( inside( m_regions[ i ], p ) && !f( m_regions[ i ] ) ) return;
            auto it = m_grid.find( cell_key( cell_of( p[ 0 ] ), cell_of( p[ 1 ] ), cell_of( p[ 2 ] ) ) );
            if ( it == m_grid.end() ) return;
            for ( std::uint32_t i : it->second )
                if ( inside( m_regions[ i ], p ) && !f( m_regions[ i ] ) ) return;
        }

        void add_ball( index_t v, const vec& center, double radius );
        void add_capsule( const input_segment& segment, const vec& a, const vec& b, double radius );
        static bool inside( const region& b, const vec& p );
        static std::uint64_t cell_key( long long x, long long y, long long z );
        long long cell_of( double x ) const;
        void build_grid();

        std::vector<region> m_regions;
        std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> m_grid;
        std::vector<std::uint32_t> m_everywhere; // regions that span too many cells
        double m_cell = 0;
        std::vector<index_t> m_vertex_ids;
        std::vector<double> m_vertex_radii;
        std::vector<index_t> m_segment_ids;
        std::vector<double> m_segment_radii;
    };
} // namespace tetramesh::refine
