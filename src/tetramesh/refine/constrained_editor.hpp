#pragma once
// Inserts points and flips faces so that the constraints stay in place. Decides nothing
// about where to insert; that is refinement_steps. All changes are checked exactly by the
// triangulation.

#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/refine/working_mesh.hpp"
#include "tetramesh/support/function_ref.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    enum class insert_outcome
    {
        inserted,
        rejected,   ///< invalid, or too close to a vertex; nothing changed
        blocked,    ///< a constraint face lies between the start and the point
        encroaches, ///< the point encroaches on constraints of its cavity
        foreign,    ///< the cavity needs another region
    };

    /// A region of a parallel round: only tetrahedra that `owned` accepts are changed.
    /// Faces that could not be flipped for this reason are listed in `deferred`, by
    /// tetrahedron.
    struct round_access
    {
        delaunay::triangulation::region_context* region = nullptr;
        delaunay::triangulation::tet_predicate owned;
        std::vector<index_t> deferred;
    };

    struct insert_request
    {
        index_t point = invalid_index; ///< in the store; removed again unless inserted
        index_t start = invalid_index; ///< where the search starts
        bool check_encroachment = true;
        bool check_faces = true; ///< also subfacets, not only subsegments
        /// The facets the point lies in.
        std::span<const index_t> crossable_facets{};
        /// The subsegment the point splits.
        std::uint64_t splitting_edge = no_edge;
        /// Smallest distance from the point to other vertices.
        double floor = 0;
        /// Also at least local_factor times the feature size at the point, where that is
        /// below floor_cap.
        double local_factor = 0;
        double floor_cap = 0;
    };

    class constrained_editor
    {
    public:
        using created_callback = support::function_ref<void( index_t )>;

        /// round: nullptr outside rounds.
        constrained_editor( working_mesh& mesh, constraint_table& constraints, round_access* round )
            : m_mesh( mesh ), m_constraints( constraints ), m_round( round )
        {
        }

        /// Inserts the point and restores the local Delaunay property around it.
        /// on_created gets every new tetrahedron.
        insert_outcome insert( const insert_request& r, created_callback on_created );

        /// Lawson flips, starting at the faces of `seeds`.
        void restore_delaunay( std::span<const index_t> seeds, created_callback on_created );

        // What the last insert() encroached on.
        [[nodiscard]] const std::vector<std::uint64_t>& hit_edges() const noexcept { return m_hit_edges; }
        [[nodiscard]] const std::vector<triple>& hit_faces() const noexcept { return m_hit_faces; }
        [[nodiscard]] const triple& blocking_face() const noexcept { return m_blocking; }

        /// Feature size per vertex (nullptr: none), extended to the points inserted. In a
        /// round it must have room for them already.
        void set_feature_size( std::vector<double>* size, const feature_field* field ) noexcept
        {
            m_feature_size = size;
            m_feature_field = field;
        }

        [[nodiscard]] std::size_t rejected() const noexcept { return m_rejected; }
        [[nodiscard]] std::size_t below_floor() const noexcept { return m_below_floor; }
        [[nodiscard]] std::size_t flips() const noexcept { return m_flips; }

    private:
        using cavity = delaunay::triangulation::cavity;

        result<cavity> find_cavity( const insert_request& r ) const;
        // Fills m_hit_edges and m_hit_faces.
        void find_encroached( const insert_request& r, const cavity& c );
        // Every new edge joins p to the boundary of the cavity, so this bounds the
        // shortest one. Stores the feature size of p.
        bool keeps_distance( const insert_request& r, const cavity& c );
        // Empty: refused.
        std::vector<index_t> commit( const insert_request& r, const cavity& c );
        insert_outcome refuse( insert_outcome why );

        // A tetrahedron as it was when pushed, and how many of its faces are still to be
        // checked.
        struct face_entry
        {
            index_t t;
            tetrahedron_vertices v;
            std::uint32_t faces_left;
        };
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
        bool flip( index_t t, std::size_t i, std::vector<index_t>& created );
        // de crosses the face.
        flip_result flip_2_3( const flip_face& f, std::vector<index_t>& created );
        // d, e and the edge xy are coplanar and xy has four tetrahedra: de replaces xy. z
        // is the third vertex of the face.
        flip_result flip_4_4( const flip_face& f, index_t x, index_t y, index_t z, std::vector<index_t>& created );
        // The edge xy has three tetrahedra.
        flip_result flip_3_2( const flip_face& f, index_t x, index_t y, index_t z, std::vector<index_t>& created );

        // parents[ k ]: the old tetrahedron whose space the k-th new one takes (empty:
        // the last finite one).
        flip_result replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets,
                             std::vector<index_t>& created, std::span<const index_t> parents = {} );

        working_mesh& m_mesh;
        constraint_table& m_constraints;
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
