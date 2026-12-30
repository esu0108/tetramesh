#pragma once
// A mesh of tetrahedra, closed by "ghosts" with an infinite vertex, and its changes. It is built
// from points or from the tetrahedra of a domain.

#include "tetramesh/delaunay/star_seeds.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/support/function_ref.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::delaunay
{
    using geometry::point3d;

    /// The infinite vertex of the ghosts.
    inline constexpr index_t infinite_vertex = invalid_index - 1;

    /// The adjacency stores 4 * tetrahedron + face.
    inline constexpr std::size_t max_tetrahedra = ( std::size_t{ 1 } << 30 ) - 1;

    /// A finite tetrahedron has orient3d( v ) > 0. A ghost has one infinite vertex; with
    /// any point beyond its hull face in place of that vertex, it is positively oriented.
    /// Face i is opposite v[ i ]; adj[ i ] is 4 * neighbor + the number of the face
    /// there. A free slot has v[ 0 ] == invalid_index.
    struct tetrahedron
    {
        std::array<index_t, 4> v;
        std::array<index_t, 4> adj;

        /// Across face i.
        [[nodiscard]] index_t neighbor( std::size_t i ) const noexcept { return adj[ i ] >> 2; }
        [[nodiscard]] std::size_t neighbor_face( std::size_t i ) const noexcept { return adj[ i ] & 3u; }
    };

    struct delaunay_options
    {
        /// A permutation of the points; empty for the default. Affects only the speed.
        std::vector<index_t> insertion_order;
        std::uint64_t seed = 0x7E55E7A0ull;
        /// For the default order only; the insertion is sequential.
        unsigned threads = 1;
        support::progress_scope progress;
        /// See geometry::point_store.
        std::shared_ptr<const geometry::common_planes> planes;
    };

    struct delaunay_statistics
    {
        std::size_t input_points = 0;
        std::size_t inserted_points = 0;
        std::size_t duplicate_points = 0;
        std::size_t walk_steps = 0;
        std::size_t walk_fallbacks = 0; ///< searches of all tetrahedra; not expected
        std::size_t cavity_tetrahedra = 0;
        std::size_t max_cavity_tetrahedra = 0;
    };

    struct cavity;

    class triangulation
    {
    public:
        /// State of one region in a parallel round.
        struct region_context
        {
            std::vector<index_t> free_slots;
            index_t next_slot = 0;
            index_t end_slot = 0;
            geometry::point_block points;

            [[nodiscard]] std::size_t slots_left() const noexcept
            {
                return free_slots.size() + ( end_slot - next_slot );
            }
        };

        /// The Delaunay tetrahedralization of the convex hull of the points. Degenerate cases are
        /// decided by Simulation of Simplicity (sos.hpp), so the result is unique.
        /// Errors: invalid_input (non-finite coordinates), numerical_failure (coordinate
        /// range), unsupported_geometry (all points coplanar, or capacity),
        /// out_of_memory.
        [[nodiscard]] static result<triangulation> build( std::span<const point3d> points,
                                                          const delaunay_options& options = {},
                                                          delaunay_statistics* statistics = nullptr );

        /// The triangulation of a domain from its tetrahedra. Its boundary faces get
        /// ghosts, so the outside is never entered. The domain need not be convex, and parts of
        /// it may touch only along edges or at vertices.
        /// Errors: invalid_input (not a valid domain), unsupported_geometry (capacity),
        /// out_of_memory.
        [[nodiscard]] static result<triangulation> from_tetrahedra( geometry::point_store store,
                                                                    std::span<const std::array<index_t, 4>> tets );

        using tet_predicate = support::function_ref<bool( index_t )>;

        /// The input points, then the added ones.
        [[nodiscard]] const geometry::point_store& store() const noexcept { return m_store; }

        [[nodiscard]] std::size_t slot_count() const noexcept { return m_tets.size(); }
        [[nodiscard]] bool alive( index_t t ) const noexcept { return m_tets[ t ].v[ 0 ] != invalid_index; }
        [[nodiscard]] bool is_ghost( index_t t ) const noexcept
        {
            const auto& v = m_tets[ t ].v;
            return v[ 0 ] == infinite_vertex || v[ 1 ] == infinite_vertex || v[ 2 ] == infinite_vertex ||
                   v[ 3 ] == infinite_vertex;
        }
        [[nodiscard]] const tetrahedron& tet( index_t t ) const noexcept { return m_tets[ t ]; }

        /// The vertex of every point: itself, or an earlier one at the same position.
        [[nodiscard]] std::span<const index_t> vertex_of_point() const noexcept { return m_vertex_of_point; }

        [[nodiscard]] std::vector<std::array<index_t, 4>> finite_tetrahedra() const;

        /// A tetrahedron or ghost at v; invalid_index if v is no vertex.
        [[nodiscard]] index_t incident_tetrahedron( index_t v ) const noexcept { return m_star_seeds.first( v ); }

        /// A tetrahedron or ghost with the edge uv; invalid_index if it is none.
        [[nodiscard]] index_t tetrahedron_at_edge( index_t u, index_t v ) const;
        [[nodiscard]] bool has_edge( index_t u, index_t v ) const
        {
            return tetrahedron_at_edge( u, v ) != invalid_index;
        }

        /// Calls f( tetrahedron, w ) for the tetrahedra around the edge uv, ghosts included, in
        /// the order of the ring: starts with `start`, which must have the edge; w is the
        /// vertex shared with the one before. Stops early, and returns false, if f does.
        template <typename F>
        bool walk_around_edge( index_t start, index_t u, index_t v, F&& f ) const;

        [[nodiscard]] bool has_face( index_t a, index_t b, index_t c ) const;

        /// Finite vertices joined to u.
        void neighbors( index_t u, std::vector<index_t>& out ) const;

        /// Finite tetrahedra at u.
        void star( index_t u, std::vector<index_t>& out ) const;
        void star_with_ghosts( index_t u, std::vector<index_t>& out ) const;

        /// p is inside the (perturbed) circumsphere of t; for a ghost, beyond its hull
        /// face, or in its plane and inside the circumcircle.
        [[nodiscard]] bool in_conflict( index_t t, index_t p ) const;

        /// Removes the other tetrahedra. The rest has ghosts as after from_tetrahedra().
        /// Errors: invalid_input (the boundary is not closed). The triangulation is unusable then.
        [[nodiscard]] result<void> keep_tetrahedra( tet_predicate kept );

        /// Replaces the finite tetrahedra `region` by `new_tets`. Checked exactly, and
        /// nothing changes on an error: the new tetrahedra must be positively oriented
        /// and have the same boundary as the region, and so fill it without overlap. No
        /// vertex may be lost except `removed_vertex`, which must be.
        /// Errors: invalid_input, unsupported_geometry (capacity).
        [[nodiscard]] result<void> replace_tetrahedra( std::span<const index_t> region,
                                                       std::span<const std::array<index_t, 4>> new_tets,
                                                       std::vector<index_t>* created = nullptr,
                                                       region_context* in_round = nullptr,
                                                       index_t removed_vertex = invalid_index );

        /// The same with a new vertex p, which is already in the store. Not for parallel
        /// rounds.
        [[nodiscard]] result<void> insert_by_replacement( index_t p, std::span<const index_t> region,
                                                          std::span<const std::array<index_t, 4>> new_tets,
                                                          std::vector<index_t>* created = nullptr );

        /// Connects p to the boundary of the cavity (see cavity.hpp), checked exactly. Returns the new
        /// tetrahedra in the order of the boundary faces.
        [[nodiscard]] result<std::vector<index_t>> commit_cavity( index_t p, const cavity& c,
                                                                  region_context* region = nullptr );
        /// Whether the exact checks of commit_cavity() accept it. The cavity must not have ghosts.
        [[nodiscard]] bool can_commit( index_t p, const cavity& c ) const;

        // Parallel rounds: between begin_round() and end_round(), several threads may
        // change the triangulation at once, each with its own region_context, if no
        // thread reads or changes a tetrahedron another one owns. Slots and point ids
        // come from blocks reserved here for each region, so the result does not depend
        // on timing.
        void begin_round( std::span<region_context> regions, std::span<const std::size_t> tetrahedron_slots,
                          std::span<const std::size_t> point_slots, std::span<const std::size_t> segment_slots = {},
                          std::span<const std::size_t> facet_slots = {} );
        /// Gives unused slots back. Unused point ids stay until compact_vertices().
        void end_round( std::span<region_context> regions );
        /// Removes unused point ids, keeping the order. Returns old id -> new id
        /// (invalid_index if removed).
        std::vector<index_t> compact_vertices();

    private:
        friend class point_editor;
        class point_insertion;
        class replacement;
        class star_replacement;

        triangulation() = default;

        // Returns the boundary faces (encoded).
        [[nodiscard]] result<std::vector<index_t>> add_tetrahedra( std::span<const std::array<index_t, 4>> tets );
        // Adds one ghost per boundary face. m_star_seeds must have a tetrahedron at each vertex, and
        // gets those of the other parts.
        [[nodiscard]] result<void> close_boundary( std::span<const index_t> boundary );
        [[nodiscard]] result<std::vector<index_t>> add_ghosts( std::span<const index_t> boundary );
        void find_other_star_parts( std::span<const index_t> ghosts );
        void link( index_t a, index_t b ); // encoded faces
        void set_vertices( index_t t, const std::array<index_t, 4>& v );

        // The tetrahedra of p and the boundary faces. Nothing if a face is not one of its owner.
        [[nodiscard]] std::optional<std::vector<std::array<index_t, 4>>> joined_to_boundary( index_t p,
                                                                                             const cavity& c ) const;
        // replace_tetrahedra() for a cavity without ghosts: every new tetrahedron joins p to
        // the boundary face with the same number.
        [[nodiscard]] result<void> replace_by_star( index_t p, const cavity& c,
                                                    std::span<const std::array<index_t, 4>> new_tets,
                                                    std::vector<index_t>& created, region_context* in_round );
        // Slots for n tetrahedra; false, with nothing changed, if there are not enough.
        bool allocate( std::size_t n, std::vector<index_t>& slots, region_context* in_round );

        void collect_star( index_t u, std::vector<index_t>& out, bool include_ghosts ) const;
        // Calls f( t ) for the tetrahedra and ghosts at u that are connected to those in `seen`, which
        // gets all of them, until it returns true. Returns that one; invalid_index if there is none.
        template <typename F>
        index_t walk_star( index_t u, std::vector<index_t>& seen, F&& f ) const;
        // The same for all tetrahedra and ghosts at u.
        template <typename F>
        index_t find_at_vertex( index_t u, std::vector<index_t>& seen, F&& f ) const;
        index_t allocate( region_context* in_round = nullptr );
        void release( index_t t, region_context* in_round = nullptr );

        geometry::point_store m_store;
        std::vector<tetrahedron> m_tets;
        std::vector<index_t> m_free;
        std::vector<index_t> m_vertex_of_point;
        star_seeds m_star_seeds;
    };

    template <typename F>
    bool triangulation::walk_around_edge( index_t start, index_t u, index_t v, F&& f ) const
    {
        index_t t = start;
        index_t behind = support::other_vertex( m_tets[ start ].v, u, v, invalid_index );
        do
        {
            if ( !f( t, behind ) ) return false;
            const index_t ahead = support::other_vertex( m_tets[ t ].v, u, v, behind );
            t = m_tets[ t ].neighbor( support::place_of( m_tets[ t ].v, behind ) );
            behind = ahead;
        } while ( t != start );
        return true;
    }
} // namespace tetramesh::delaunay
