#pragma once
// Delaunay tetrahedralization of the convex hull of a point set by incremental insertion
// (Bowyer 1981, Watson 1981). The hull is closed by "ghost" tetrahedra with an infinite
// vertex; degenerate cases are decided by Simulation of Simplicity (sos.hpp), so the
// result is unique.

#include "tetramesh/delaunay/star_seeds.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/support/function_ref.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <cstdint>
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
            index_t hint = invalid_index; ///< the finite tetrahedron created last
            std::size_t inserted = 0;

            [[nodiscard]] std::size_t slots_left() const noexcept
            {
                return free_slots.size() + ( end_slot - next_slot );
            }
        };

        /// Errors: invalid_input (non-finite coordinates), numerical_failure (coordinate
        /// range), unsupported_geometry (all points coplanar, or capacity),
        /// out_of_memory.
        [[nodiscard]] static result<triangulation> build( std::span<const point3d> points,
                                                          const delaunay_options& options = {} );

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

        [[nodiscard]] const delaunay_statistics& statistics() const noexcept { return m_stats; }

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

        /// A tetrahedron near q, by a walk with rounded coordinates; invalid_index if it
        /// leaves the hull.
        [[nodiscard]] index_t nearby_tetrahedron( const point3d& q, index_t from ) const;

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

        struct cavity_face
        {
            std::array<index_t, 3> face; ///< oriented toward the cavity
            index_t owner;               ///< its tetrahedron in the cavity
            /// Neither a constraint nor on the hull, and the tetrahedron beyond it is not in
            /// conflict with the point.
            bool settled = false;
        };
        /// Where a point can be inserted: the tetrahedra containing it and those in
        /// conflict with it, without crossing constraint faces (except those of its own
        /// facet, which it splits), and reduced until p sees the whole boundary. If a
        /// constraint face or the hull lies between `start` and p, `blocked` is set.
        struct cavity
        {
            bool blocked = false;
            /// A tetrahedron outside the search region is needed. Nothing else is set.
            bool foreign = false;
            std::array<index_t, 3> blocking_face{};
            std::vector<index_t> tets;
            std::vector<cavity_face> boundary;
            /// Constraint edges between p and a constraint face in the same plane whose
            /// circumcircle contains p. If they are not split before p is inserted, the mesh is
            /// not Delaunay there: the tetrahedron at the face stays.
            std::vector<std::array<index_t, 2>> edges_between;
        };
        using face_predicate = support::function_ref<bool( const std::array<index_t, 3>& )>;
        using edge_predicate = support::function_ref<bool( index_t, index_t )>;
        /// The tetrahedra that a search may enter, and a box around their vertices: a search that
        /// needs others ends sooner if it is known.
        struct search_region
        {
            tet_predicate contains;
            geometry::bounding_box bounds = geometry::bounding_box::unbounded();
        };
        /// p is in the store but not a vertex yet. region: nullptr for all tetrahedra; it must
        /// contain `start`.
        [[nodiscard]] result<cavity> find_cavity( index_t p, index_t start, face_predicate is_constraint,
                                                  face_predicate can_cross = {}, edge_predicate is_constraint_edge = {},
                                                  const search_region* region = nullptr ) const;
        /// Connects p to the boundary of the cavity, checked exactly. Returns the new
        /// tetrahedra in the order of the boundary faces.
        [[nodiscard]] result<std::vector<index_t>> commit_cavity( index_t p, const cavity& c,
                                                                  region_context* region = nullptr );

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
        class cavity_search;
        class replacement;
        class star_replacement;

        triangulation() = default;

        void initialize( index_t a, index_t b, index_t c, index_t d );
        // Returns the boundary faces (encoded).
        [[nodiscard]] result<std::vector<index_t>> add_tetrahedra( std::span<const std::array<index_t, 4>> tets );
        // Adds one ghost per boundary face. m_star_seeds must have a tetrahedron at each vertex, and
        // gets those of the other parts.
        [[nodiscard]] result<void> close_boundary( std::span<const index_t> boundary );
        [[nodiscard]] result<std::vector<index_t>> add_ghosts( std::span<const index_t> boundary );
        void find_other_star_parts( std::span<const index_t> ghosts );
        void link( index_t a, index_t b ); // encoded faces
        void set_vertices( index_t t, const std::array<index_t, 4>& v );

        // replace_tetrahedra() for a cavity without ghosts: every new tetrahedron joins p to
        // the boundary face with the same number.
        [[nodiscard]] result<void> replace_by_star( index_t p, const cavity& c,
                                                    std::span<const std::array<index_t, 4>> new_tets,
                                                    std::vector<index_t>& created, region_context* in_round );
        // Slots for n tetrahedra; false, with nothing changed, if there are not enough.
        bool allocate( std::size_t n, std::vector<index_t>& slots, region_context* in_round );

        void insert( index_t p );
        // Collects the tetrahedra in conflict with p in m_cavity and the faces around
        // them in m_boundary.
        void grow_cavity( index_t p, index_t start );
        // Joins p to every face of m_boundary.
        void fill_cavity();
        // Changes the cavity so that p sees all of its boundary and every vertex stays on it. Only
        // uncertain signs can make that necessary. Throws contradicting_signs if it cannot.
        void make_star_shaped( index_t p, index_t start );
        // One change for a face that p does not see; false if there is none.
        bool fix_hidden_face( index_t p, index_t start );
        // One change for a vertex that is not on the boundary; false if there is none.
        bool fix_enclosed_vertex( index_t p );
        // Leaves out what is not connected to start.
        void keep_connected_cavity( index_t start );
        void add_boundary_face( index_t c, std::size_t i, index_t p );
        // Whether tetrahedron t contains p, also on its boundary.
        [[nodiscard]] bool contains( index_t t, index_t p ) const;
        // The marks of the current cavity.
        [[nodiscard]] std::uint32_t in_cavity() const { return m_epoch; }
        [[nodiscard]] std::uint32_t outside() const { return m_epoch + 1; }
        index_t locate( index_t p );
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
        std::vector<std::uint32_t> m_mark; // per tetrahedron: in_cavity(), outside() or an older mark
        std::uint32_t m_epoch = 0;         // increased by 2 for every cavity
        std::vector<index_t> m_vertex_of_point;
        star_seeds m_star_seeds;
        index_t m_hint = 0;
        std::uint64_t m_rng = 0;
        delaunay_statistics m_stats;

        // Buffers of insert().
        std::vector<index_t> m_stack;
        std::vector<index_t> m_cavity;
        std::vector<index_t> m_removed; // left out of the cavity by make_star_shaped()
        struct boundary_face
        {
            std::array<index_t, 4> v; // vertices of the tetrahedron, with p in place of the cavity vertex
            std::size_t p_index;
            index_t outer; // encoded neighbor
        };
        std::vector<boundary_face> m_boundary;
        struct pending_link
        {
            index_t lo, hi; // the vertices of a face besides p
            index_t face;   // encoded
        };
        std::vector<pending_link> m_links;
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
