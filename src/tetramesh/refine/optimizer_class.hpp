#pragma once
// Shared by the source files of the optimizer.

#include "tetramesh/refine/attempt_memory.hpp"
#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/optimizer.hpp"
#include "tetramesh/refine/quality_limits.hpp"
#include "tetramesh/refine/region_rounds.hpp"
#include "tetramesh/refine/triangle_chart.hpp"
#include "tetramesh/refine/working_mesh.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::refine::optimizing
{
    using delaunay::triangulation;
    using geometry::sign;

    /// The worst first; ties by slot.
    struct work_item
    {
        double quality;
        index_t t;
        auto operator<=>( const work_item& ) const = default;
    };

    /// Works on its own part of the list and changes only tetrahedra with all four
    /// vertices in it. Items that need more go to the next round, and at last to the
    /// sequential loop.
    struct optimizer_region
    {
        triangulation::region_context* context = nullptr;
        const std::vector<region_id>* vertex_region = nullptr;
        region_id id = no_region;
        bool foreign = false; ///< the operation needed another region

        [[nodiscard]] bool owns( const tetrahedron_vertices& v ) const
        {
            return ( *vertex_region )[ v[ 0 ] ] == id && ( *vertex_region )[ v[ 1 ] ] == id &&
                   ( *vertex_region )[ v[ 2 ] ] == id && ( *vertex_region )[ v[ 3 ] ] == id;
        }
    };

    constexpr std::size_t max_ring = 7; ///< for edge removal

    /// The tetrahedra around an edge ab: number k is a, b, vertices[ k ], vertices[ k + 1
    /// ].
    struct edge_ring
    {
        std::vector<index_t> tets;
        std::vector<index_t> vertices; ///< in cyclic order
    };

    class optimizer
    {
    public:
        optimizer( working_mesh& mesh, const optimize_options& options );

        result<optimize_statistics> run();

    private:
        optimizer( optimizer& main, optimizer_region& region );

        // Returns the number of changes.
        std::size_t run_pass();
        std::vector<work_item> poor_tetrahedra() const;
        // Per vertex: it belongs to an inverted tetrahedron.
        std::vector<char> vertices_to_repair() const;
        // Next to poor tetrahedra with all vertices on the surface.
        std::size_t insert_for_quality();
        // Next to each remaining inverted tetrahedron. An interior point is not rounded.
        std::size_t insert_for_repair();
        // A flip or else a smoothing.
        bool process( index_t t );
        [[nodiscard]] bool is_inverted( index_t t ) const
        {
            return m_mesh.usable( t ) && !m_mesh.is_positive_rounded( m_mesh.tr.tet( t ).v );
        }
        std::size_t count_inverted() const;
        double min_dihedral() const;

        struct region_work;
        std::size_t round_threshold() const;
        bool rounds_worthwhile( std::size_t items ) const;
        std::size_t region_count( std::size_t items ) const;
        std::size_t parallel_pass( std::span<const work_item> work );
        // Returns the items for the next round.
        std::vector<std::size_t> run_round( std::span<const work_item> work, std::span<const std::size_t> items,
                                            std::size_t regions, std::size_t& changes );
        void merge( const optimizer& region );
        // Always true outside rounds.
        bool owned( index_t t )
        {
            if ( m_region == nullptr || m_region->owns( m_mesh.tr.tet( t ).v ) ) return true;
            m_region->foreign = true;
            return false;
        }
        // `failed` is called unless the attempt succeeds or needs another region.
        template <typename Attempt, typename Failed>
        bool try_once( Attempt&& attempt, Failed&& failed )
        {
            const bool was_foreign = m_region != nullptr && m_region->foreign;
            if ( m_region != nullptr ) m_region->foreign = false;
            if ( attempt() ) return true;
            if ( m_region == nullptr || !m_region->foreign ) failed();
            if ( m_region != nullptr ) m_region->foreign = m_region->foreign || was_foreign;
            return false;
        }

        // False if the exact checks refuse it. All of `old` must be in one region.
        bool replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets );
        void touch_vertices( std::span<const index_t> tets );

        bool remove_face( index_t t );
        bool remove_some_edge( index_t t );
        // Replaces the tetrahedra around ab by the best triangulation of their other
        // vertices, joined to a and to b (Shewchuk's dynamic programming).
        bool remove_edge( index_t a, index_t b );
        // Empty if a constraint, another region or the number of tetrahedra prevents the
        // removal.
        std::optional<edge_ring> ring_around( index_t a, index_t b );

        // A flat tetrahedron between surface points often cannot be removed by flips. A
        // new interior point then replaces the smallest region around it that the point
        // sees.
        struct star_region
        {
            triangulation::cavity cavity;
            std::vector<tetrahedron_vertices> tets; ///< p joined to the boundary faces
        };
        // From the centroid of t, away from its input faces and toward its neighbors.
        std::vector<vec> insertion_candidates( index_t t ) const;
        // The first candidate that works.
        bool insert_near( index_t t );
        // The best candidate, if it improves the worst quality and keeps the limits.
        bool insert_improving( index_t t );
        // Removes the point again unless f( p ) returns true.
        template <typename F>
        bool with_point( const vec& x, F&& f );
        // Empty if there is no such region.
        std::optional<star_region> region_seen_from( index_t p, index_t t ) const;
        // Adds the tetrahedra beyond the faces that p does not see. Empty if this does
        // not end.
        std::vector<index_t> grow_visible( index_t p, index_t t ) const;
        bool commit( index_t p, const star_region& region );

        bool smooth( index_t t );
        bool movable( index_t v ) const;
        bool smooth_vertex( index_t v );
        bool smooth_interior( index_t v );
        // Moves a point on its segment or in its triangle, so the surface is kept
        // exactly. The tetrahedra outside the mesh must stay valid too.
        struct boundary_chart;
        bool smooth_on_boundary( index_t v );
        // Fills m_star and m_unmeshed; false if v cannot be moved.
        bool interior_star( index_t v );
        bool boundary_star( index_t v );
        std::optional<boundary_chart> chart_of( index_t v ) const;
        std::optional<boundary_chart> segment_chart_of( index_t v ) const;
        // The centroid of the neighbors, and the apex that makes the worst tetrahedron
        // regular.
        std::vector<vec> smoothing_targets( index_t v ) const;
        // So that star_quality() can stop early.
        void sort_worst_first();
        // Worst quality with v at p; -1 if the limits do not allow it. Exact only above
        // the cutoff.
        double star_quality( index_t v, const vec& p, const limit_budget& allowed, double cutoff ) const;
        // Exactly.
        bool star_is_positive() const;

        working_mesh& m_mesh;
        const optimize_options& m_options;
        constraint_table m_constraints;
        quality_measure m_measure;
        double m_threshold; ///< quality below which a tetrahedron is poor
        optimizer_region* m_region = nullptr;
        attempt_memory m_attempts;
        optimize_statistics m_stats;
        std::vector<index_t> m_around;
        std::vector<index_t> m_star, m_unmeshed; // of the vertex being smoothed
    };
} // namespace tetramesh::refine::optimizing
