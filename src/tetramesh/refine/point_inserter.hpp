#pragma once
// Creates points and inserts them into the mesh, for the main loop of the refinement or for
// a region of a parallel round.

#include "tetramesh/refine/constrained_editor.hpp"
#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/point_source.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/refine/refinement_region.hpp"
#include "tetramesh/refine/splittable_constraints.hpp"
#include "tetramesh/refine/work_queue.hpp"

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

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

    class point_inserter
    {
    public:
        /// id: invalid_index unless the point was inserted.
        struct attempt
        {
            insert_outcome outcome = insert_outcome::rejected;
            index_t id = invalid_index;
        };

        /// created: gets the new tetrahedra and their constraints.
        point_inserter( refinement_state& state, constraint_table& constraints,
                        const splittable_constraints& splittable, work_queue& created, current_region region );

        // If the region has no room for the point or does not own its cavity, these defer the
        // current step and return insert_outcome::foreign.
        /// start: the tetrahedron where the search for p begins.
        attempt insert_interior( const vec& p, index_t start, bool check_encroachment = true );
        /// Splits subsegment k at parameter t of its segment. facets: the input facets that
        /// have the segment as a side. Of encroachment, only cavity::edges_between is checked.
        attempt insert_on_segment( std::uint64_t k, const input_segment& segment, double t,
                                   std::span<const index_t> facets );
        /// The point lies in subfacet f of the facet, or next to it. Only encroachment on
        /// subsegments is checked, or cavity::edges_between alone.
        attempt insert_on_facet( const triple& f, index_t facet, const facet_position& at, bool check_encroachment );

        /// Flips faces around these tetrahedra until the mesh is Delaunay there.
        void restore_delaunay( std::span<const index_t> tetrahedra );

        // What stood in the way of the last point. Changed by the next insertion.
        [[nodiscard]] const std::vector<std::uint64_t>& encroached_edges() const { return m_editor.hit_edges(); }
        [[nodiscard]] const std::vector<triple>& encroached_faces() const { return m_editor.hit_faces(); }
        [[nodiscard]] const triple& blocking_face() const { return m_editor.blocking_face(); }

        /// How many more points may be inserted.
        [[nodiscard]] std::size_t budget() const noexcept { return m_budget; }
        void set_budget( std::size_t points ) noexcept { m_budget = points; }
        /// Points that regions inserted from the budget of the main loop.
        void spend( std::size_t points ) noexcept { m_budget -= points < m_budget ? points : m_budget; }

        /// The tetrahedron being refined, if any. Points may be closer together while it is
        /// above the size.
        void set_refined( const std::optional<sized_tetrahedron>& t ) { m_refined = t; }
        [[nodiscard]] split_floor::purpose purpose() const
        {
            return m_refined ? m_state.purpose_of( *m_refined ) : split_floor::purpose();
        }

        [[nodiscard]] step_counts counts() const;

    private:
        struct checks
        {
            bool encroachment = true;
            bool faces = true;                  ///< also encroachment on subfacets
            std::span<const index_t> facets{};  ///< the input facets the point lies in
            std::uint64_t subsegment = no_edge; ///< the subsegment it splits
        };
        // p was just added to the store. counter: of its kind.
        attempt insert( index_t p, index_t start, const checks& how, std::size_t& counter );
        attempt refuse( index_t p );
        index_t tetrahedron_with( std::initializer_list<index_t> vertices );

        refinement_state& m_state;
        constrained_mesh& m_mesh;
        work_queue& m_created;
        current_region m_region;
        constrained_editor m_editor;
        point_source m_points;
        std::size_t m_budget = 0;
        std::optional<sized_tetrahedron> m_refined;
        step_counts m_counts; // without those of the editor
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::refine
