#pragma once
// Inserts points and flips faces so that the constraints stay in place. The
// caller decides where to insert. All changes are checked exactly by the triangulation.

#include "tetramesh/refine/edge_floor.hpp"
#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/refine/meshed_directions.hpp"
#include "tetramesh/refine/splittable_constraints.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    enum class insert_outcome
    {
        inserted,
        rejected,   ///< invalid, or too close to a vertex; nothing changed
        blocked,    ///< a constraint face lies between the start and the point
        encroaches, ///< the point encroaches on constraints of its cavity
        foreign,    ///< the cavity needs another region
    };

    /// In a parallel round, only the tetrahedra of the region are changed.
    struct round_access
    {
        rounds::round_region region;
        /// Tetrahedra with a face that could not be flipped for this reason.
        std::vector<index_t> deferred_flips;
    };

    struct insert_request
    {
        index_t point = invalid_index; ///< in the store; removed again unless inserted
        index_t start = invalid_index; ///< where the search starts
        /// Otherwise only the cavity's edges_between count as encroached on.
        bool check_encroachment = true;
        bool check_faces = true; ///< also subfacets, not only subsegments
        /// The facets the point lies in.
        std::span<const index_t> crossable_facets{};
        /// The subsegment the point splits.
        std::uint64_t splitting_edge = no_edge;
        /// Returns the smallest distance from the point to other vertices. Called only if
        /// nothing else prevents the insertion.
        support::function_ref<edge_floor()> floor;
    };

    class constrained_editor
    {
    public:
        using created_callback = support::function_ref<void( index_t )>;

        /// round: nullptr outside rounds.
        constrained_editor( working_mesh& mesh, constraint_table& constraints, const splittable_constraints& splittable,
                            round_access* round )
            : m_mesh( mesh ), m_constraints( constraints ), m_splittable( splittable ), m_round( round )
        {
        }

        /// Inserts the point and restores the local Delaunay property around it.
        /// on_created gets every new tetrahedron.
        insert_outcome insert( const insert_request& r, created_callback on_created );

        /// Lawson flips, starting at the faces of `seeds`.
        void restore_delaunay( std::span<const index_t> seeds, created_callback on_created, unsigned threads );

        // What the last insert() encroached on.
        [[nodiscard]] const std::vector<std::uint64_t>& hit_edges() const noexcept { return m_hit_edges; }
        [[nodiscard]] const std::vector<triple>& hit_faces() const noexcept { return m_hit_faces; }
        [[nodiscard]] const triple& blocking_face() const noexcept { return m_blocking; }

        /// Feature size per vertex (nullptr: none), extended to the points inserted: exact
        /// on constraints, an upper bound inside the volume. In a round it must have room for
        /// them already.
        void set_feature_size( std::vector<double>* size, const feature_field* field ) noexcept
        {
            m_feature_size = size;
            m_feature_field = field;
        }

        [[nodiscard]] std::size_t rejected() const noexcept { return m_rejected; }
        [[nodiscard]] std::size_t below_floor() const noexcept { return m_below_floor; }
        [[nodiscard]] std::size_t flips() const noexcept { return m_flips; }

    private:
        // Always true outside rounds. A neighbor of an owned tetrahedron is never owned by
        // another region.
        [[nodiscard]] bool owns( index_t t ) const
        {
            return m_round == nullptr || ( m_mesh.tr.alive( t ) && m_round->region.owns( m_mesh.tr.tet( t ).v ) );
        }
        [[nodiscard]] delaunay::triangulation::region_context* context() const
        {
            return m_round != nullptr ? m_round->region.context : nullptr;
        }

        using cavity = delaunay::triangulation::cavity;

        result<cavity> find_cavity( const insert_request& r ) const;
        // Fills m_hit_edges and m_hit_faces: the edges to be split before the point can be
        // inserted, and with check_encroachment, the constraints of the cavity it is close to.
        void find_encroached( const insert_request& r, const cavity& c );
        void find_encroached_in_cavity( const insert_request& r, const cavity& c );
        // Every new edge joins p to the boundary of the cavity, so this bounds the
        // shortest one. Stores the feature size of p.
        bool keeps_distance( const insert_request& r, const cavity& c );
        // From p into the tetrahedra of the output that replace the cavity.
        meshed_directions directions_into( const vec& p, const cavity& c ) const;
        struct subfacet
        {
            triple face;
            index_t facet;
            auto operator<=>( const subfacet& ) const = default;
        };
        // Those inside the cavity, which a point in it splits.
        [[nodiscard]] std::vector<subfacet> subfacets_inside( const cavity& c ) const;
        // Returns the new tetrahedra, or nothing if the triangulation refused the change.
        std::vector<index_t> commit( const insert_request& r, const cavity& c );
        insert_outcome refuse( insert_outcome why );

        // A tetrahedron as it was when pushed, and which of its faces are still to be
        // checked: one bit each.
        struct face_entry
        {
            index_t t;
            tetrahedron_vertices v;
            std::uint32_t faces;
        };
        static constexpr std::uint32_t all_faces = 0b1111;
        // The face between `t` (with d opposite) and `neighbor` (with e opposite); d is
        // on its positive side.
        struct flip_face
        {
            index_t t, neighbor;
            triple face;
            index_t d, e;
        };
        enum class flip_result
        {
            impossible,
            flipped,
            deferred, ///< needs another region
        };
        void push_faces( index_t t );
        // Whether t is a tetrahedron of the mesh, and no ghost.
        [[nodiscard]] bool is_live( index_t t ) const
        {
            return t < m_mesh.tr.slot_count() && m_mesh.tr.alive( t ) && !m_mesh.tr.is_ghost( t );
        }
        // Whether face i of t is no constraint, and has the opposite vertex of its neighbor
        // inside the circumsphere of t.
        [[nodiscard]] bool violates_delaunay( index_t t, std::size_t i ) const;
        void flip_faces( created_callback on_created );
        // The faces that can violate the Delaunay property after p was joined to the boundary
        // of the cavity: those of the boundary unless settled, and those between two new
        // tetrahedra, from the later one only.
        void push_star( index_t p, const cavity& c, std::span<const index_t> created );
        bool flip( index_t t, std::size_t i, std::vector<index_t>& created );
        // For an edge de that crosses the face.
        flip_result flip_2_3( const flip_face& f, std::vector<index_t>& created );
        // d, e and the edge xy are coplanar and xy has four tetrahedra: de replaces xy. z
        // is the third vertex of the face.
        flip_result flip_4_4( const flip_face& f, index_t x, index_t y, index_t z, std::vector<index_t>& created );
        // Fills m_around with the tetrahedra and ghosts around xy, from t; false unless there
        // are `size` of them.
        bool collect_ring( index_t t, index_t x, index_t y, std::size_t size );
        // For an edge xy with three tetrahedra.
        flip_result flip_3_2( const flip_face& f, index_t x, index_t y, index_t z, std::vector<index_t>& created );

        // parents[ k ]: the old tetrahedron whose space the k-th new one takes (empty:
        // the last finite one).
        flip_result replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets,
                             std::vector<index_t>& created, std::span<const index_t> parents = {} );

        working_mesh& m_mesh;
        constraint_table& m_constraints;
        const splittable_constraints& m_splittable;
        round_access* m_round;
        std::vector<std::uint64_t> m_hit_edges;
        std::vector<triple> m_hit_faces;
        triple m_blocking{};
        std::vector<face_entry> m_flip_stack;
        std::vector<index_t> m_around;
        std::vector<double>* m_feature_size = nullptr;
        const feature_field* m_feature_field = nullptr;
        std::size_t m_rejected = 0;
        std::size_t m_below_floor = 0;
        std::size_t m_flips = 0;
    };
} // namespace tetramesh::refine
