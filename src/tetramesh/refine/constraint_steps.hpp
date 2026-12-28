#pragma once
// The steps of the refinement that split a subsegment or a subfacet.

#include "tetramesh/refine/step_context.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    class constraint_steps
    {
    public:
        explicit constraint_steps( step_context& context )
            : m_context( context ), m_state( context.state ), m_region( context.region ), m_inserter( context.inserter )
        {
        }

        /// Splits the first constraint of the queue if it is encroached: subsegments first,
        /// then subfacets. A region puts those it cannot split into left().
        [[nodiscard]] result<void> split_next();

        // These split a constraint that is not in the queue. If it cannot be split, it is
        // given up; if it needs another region, the current step is deferred.
        [[nodiscard]] result<void> split_subsegment( std::uint64_t k );
        [[nodiscard]] result<void> split_subfacet( const triple& f );
        /// Splits those that can be split and are not shorter than min_length, up to the first
        /// that is deferred. Returns whether there were any.
        [[nodiscard]] result<bool> split_subsegments( std::span<const std::uint64_t> edges, double min_length );
        /// Inserts a point that lies in subfacet f of the facet, or next to it.
        [[nodiscard]] result<void> insert_in_facet( const triple& f, index_t facet, const facet_position& at,
                                                    bool check_encroachment = true );

        /// The constraints a region leaves to the main loop.
        [[nodiscard]] const constraint_list& left() const noexcept { return m_left; }
        [[nodiscard]] const step_counts& counts() const noexcept { return m_counts; }

    private:
        [[nodiscard]] result<void> visit_subsegment( std::uint64_t k, index_t near );
        [[nodiscard]] result<void> visit_subfacet( const triple& f, index_t near );
        // Splits the subsegments on which the point encroaches first.
        [[nodiscard]] result<void> insert_in_subsegment( std::uint64_t k, const input_segment& segment, double t );
        // The input facets that contain subsegment k and have the segment as a side.
        std::vector<index_t> facets_at( std::uint64_t k, const input_segment& segment );
        // Splits the sides of f that the point encroaches on. Returns whether there were any.
        [[nodiscard]] result<bool> split_encroached_sides( const triple& f, const vec& center );
        // The circumcenter of f lies outside the facet: splits the subsegment it lies beyond.
        [[nodiscard]] result<void> split_side_beyond( const triple& f, const facet_position& at, const vec& center );
        void give_up( const triple& f ) { m_context.skipped.insert( f ); }

        step_context& m_context;
        refinement_state& m_state;
        current_region& m_region;
        point_inserter& m_inserter;
        constraint_list m_left;
        step_counts m_counts;
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::refine
