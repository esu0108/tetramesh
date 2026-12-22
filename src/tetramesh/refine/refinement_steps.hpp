#pragma once
// The single steps of the refinement: split a subsegment, a subfacet or a bad
// tetrahedron. The main loop has one of these, and so has each region of a parallel
// round.

#include "tetramesh/refine/constrained_editor.hpp"
#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/encroachment.hpp"
#include "tetramesh/refine/point_source.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/round_region.hpp"
#include "tetramesh/support/quad_set.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <optional>
#include <set>
#include <span>
#include <unordered_set>
#include <vector>

namespace tetramesh::refine
{
    struct step_counts
    {
        std::size_t segment_points = 0;
        std::size_t facet_points = 0;
        std::size_t interior_points = 0;
        std::size_t rejected = 0;
        std::size_t unsplittable = 0;
        std::size_t flips = 0;
        std::size_t protected_skips = 0;
        std::size_t longest_edge_splits = 0;

        [[nodiscard]] std::size_t points() const noexcept { return segment_points + facet_points + interior_points; }
        step_counts& operator+=( const step_counts& other ) noexcept;
    };

    /// What is not tried again. A region also looks up what the main loop gave up.
    class given_up
    {
    public:
        explicit given_up( const given_up* main = nullptr ) : m_main( main ) {}

        [[nodiscard]] bool contains( std::uint64_t edge ) const
        {
            return m_edges.count( edge ) != 0 || ( m_main != nullptr && m_main->contains( edge ) );
        }
        [[nodiscard]] bool contains( const triple& face ) const
        {
            return m_faces.count( face ) != 0 || ( m_main != nullptr && m_main->contains( face ) );
        }
        /// v: sorted.
        [[nodiscard]] bool contains( const tetrahedron_vertices& v ) const
        {
            return m_tetrahedra.contains( v ) || ( m_main != nullptr && m_main->contains( v ) );
        }
        void insert( std::uint64_t edge ) { m_edges.insert( edge ); }
        void insert( const triple& face ) { m_faces.insert( face ); }
        void insert( const tetrahedron_vertices& v ) { m_tetrahedra.insert( v ); }

        /// There is one try per tetrahedron: false if it was used.
        bool use_long_edge_try( const tetrahedron_vertices& v )
        {
            return ( m_main == nullptr || m_main->m_long_edge_tried.count( v ) == 0 ) &&
                   m_long_edge_tried.insert( v ).second;
        }
        void return_long_edge_try( const tetrahedron_vertices& v ) { m_long_edge_tried.erase( v ); }

        void merge( const given_up& other );

    private:
        const given_up* m_main;
        std::unordered_set<std::uint64_t> m_edges;
        std::set<triple> m_faces;
        support::quad_set m_tetrahedra;
        std::set<tetrahedron_vertices> m_long_edge_tried;
    };

    class refinement_steps
    {
    public:
        /// For the main loop.
        explicit refinement_steps( refinement_state& state );
        /// For a region, which may add `budget` points.
        refinement_steps( refinement_steps& main, round_region& region, std::size_t budget );
        refinement_steps( const refinement_steps& ) = delete;
        refinement_steps& operator=( const refinement_steps& ) = delete;

        void set_budget( std::size_t budget ) noexcept { m_budget = budget; }
        [[nodiscard]] std::size_t budget_left() const noexcept
        {
            return m_budget > m_counts.points() ? m_budget - m_counts.points() : 0;
        }
        [[nodiscard]] step_counts counts() const;

        // In a fixed order.
        void queue_constraints();
        [[nodiscard]] bool constraints_queued() const noexcept
        {
            return !m_edge_queue.empty() || !m_face_queue.empty();
        }
        /// Subsegments first. A region leaves those it does not own to the main loop.
        [[nodiscard]] result<void> split_next_constraint();
        /// Inserts the circumcenter, or splits what is in its way.
        [[nodiscard]] result<void> refine_tetrahedron( index_t t );
        /// Only if that needs no other split.
        [[nodiscard]] index_t insert_unhindered( const vec& p, index_t t );

        void restore_delaunay( std::span<const index_t> tetrahedra );

        /// Created by the steps and not checked yet.
        [[nodiscard]] std::deque<queued_tetrahedron>& tetrahedra() noexcept { return m_tetrahedra; }
        void clear_queues();
        [[nodiscard]] bool skipped( const tetrahedron_vertices& v ) const
        {
            return m_given_up.contains( support::sorted( v ) );
        }

        // After slots or points were reserved.
        void ensure_slots();
        /// After the round.
        void merge( refinement_steps& region );

    private:
        refinement_steps( refinement_state& state, round_region* region, std::size_t budget, const given_up* main );

        struct insertion
        {
            bool check_encroachment = true;
            bool check_faces = true;            ///< else subsegments only
            std::span<const index_t> facets{};  ///< the input facets the point lies in
            std::uint64_t subsegment = no_edge; ///< the subsegment it splits
        };
        insert_outcome insert( index_t p, index_t start, const insertion& how );
        void queue_created( index_t t );

        result<void> split_segment( index_t u, index_t v );
        // The input facets with a subfacet at uv and the segment as a side.
        std::vector<index_t> facets_at( index_t u, index_t v, const input_segment& segment );
        [[nodiscard]] bool splittable( std::uint64_t k ) const
        {
            return m_constraints.has_edge( k ) && !m_given_up.contains( k );
        }

        [[nodiscard]] bool splittable( const triple& f ) const
        {
            return m_constraints.has_face( f ) && !m_given_up.contains( f );
        }
        result<void> split_facet( const triple& f );
        // Those its circumcenter encroaches on; false if there are none.
        result<bool> split_encroached_sides( const triple& f, const vec& center );
        // The circumcenter lies outside the facet: splits the subsegment it lies beyond.
        result<void> split_side_beyond( const triple& f, const facet_position& at, const vec& center );
        // The point is in or next to subfacet f.
        result<void> insert_in_facet( const triple& f, index_t facet, const facet_position& at,
                                      bool check_encroachment = true );
        void give_up( const triple& f ) { m_given_up.insert( f ); }

        result<void> refine_bad_tetrahedron( const queued_tetrahedron& q );
        // Splits the constraint instead. For the shape alone, only if that makes no edge
        // shorter than those of the tetrahedron.
        result<void> split_blocking_face( const queued_tetrahedron& q );
        result<void> split_encroached( const queued_tetrahedron& q );
        // If the tetrahedron is above the size, its longest edge is split once instead.
        result<void> give_up( const queued_tetrahedron& q );
        result<void> split_longest_edge( const queued_tetrahedron& q );
        // As an interior point.
        result<void> insert_midpoint( const queued_tetrahedron& q, const vec& midpoint );
        // Empty if there is none.
        std::optional<triple> subfacet_at( index_t a, index_t b );

        index_t tetrahedron_with( std::initializer_list<index_t> vertices );

        // Always true outside rounds.
        [[nodiscard]] bool owns( index_t v ) const { return m_region == nullptr || m_region->owns( v ); }
        // To the next round, or to the sequential loop before it.
        void defer( bool sequential = true )
        {
            if ( m_region == nullptr ) return;
            m_region->deferred = true;
            m_region->sequential = m_region->sequential || sequential;
        }
        [[nodiscard]] bool deferred() const { return m_region != nullptr && m_region->deferred; }

        refinement_state& m_state;
        working_mesh& m_mesh;
        round_region* m_region;
        constraint_table m_constraints;
        constrained_editor m_editor;
        encroachment m_encroachment;
        point_source m_points;
        std::size_t m_budget = 0;
        step_counts m_counts; // without those of the editor
        given_up m_given_up;
        // Lower while working for the size.
        split_floor::purpose m_purpose;
        std::deque<std::uint64_t> m_edge_queue;
        std::deque<triple> m_face_queue;
        std::deque<queued_tetrahedron> m_tetrahedra;
        std::deque<std::uint64_t> m_left_edges; // for the main loop, after a round
        std::deque<triple> m_left_faces;
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::refine
