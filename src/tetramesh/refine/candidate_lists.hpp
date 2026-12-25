#pragma once
// Lists of candidates for the rounds. Unless stated otherwise, a list is in the order of its
// tetrahedra, with each of them once.

#include "tetramesh/refine/candidate_rounds.hpp"
#include "tetramesh/refine/refinement_state.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    /// Removes and returns those that `chosen` accepts. Both parts keep their order.
    template <typename Predicate>
    [[nodiscard]] std::vector<candidate> split_off( std::vector<candidate>& candidates, Predicate&& chosen )
    {
        const auto from = std::stable_partition( candidates.begin(), candidates.end(), std::not_fn( chosen ) );
        std::vector<candidate> rest( from, candidates.end() );
        candidates.erase( from, candidates.end() );
        return rest;
    }

    /// Whether the candidate is refined before the usual ones: its circumsphere is above their
    /// largest radius. Not if its center is out of bounds: no point can go there, and splitting
    /// the surface in between instead would create more such candidates.
    [[nodiscard]] inline bool goes_first( const candidate& c, double largest_usual_radius )
    {
        return c.in_bounds && c.radius > largest_usual_radius;
    }

    /// Removes and returns those that go first.
    [[nodiscard]] std::vector<candidate> split_off_first( std::vector<candidate>& candidates,
                                                          double largest_usual_radius );

    /// Removes and returns those that come after the first `count` in the order of the queue.
    [[nodiscard]] std::vector<candidate> split_off_after( std::vector<candidate>& candidates, std::size_t count );

    /// The median of the radii. There must be candidates.
    [[nodiscard]] double median_radius( std::span<const candidate> candidates );

    /// The tetrahedra in the order of the queue.
    [[nodiscard]] std::vector<queued_tetrahedron> in_queue_order( std::vector<candidate> candidates );

    /// Candidates that wait while larger ones are refined, and new ones that join them.
    class waiting_candidates
    {
    public:
        [[nodiscard]] bool empty() const noexcept { return m_held.empty() && m_joined.empty(); }
        [[nodiscard]] std::size_t size() const noexcept { return m_held.size() + m_joined.size(); }

        /// Lets the candidates wait while others go first. None may be waiting.
        void hold( std::vector<candidate> candidates, double largest_usual_radius );

        /// Adds candidates in any order. Returns those that go before the waiting ones; none if
        /// none are waiting.
        [[nodiscard]] std::vector<candidate> join( std::vector<candidate> candidates );

        /// Removes and returns all of them.
        [[nodiscard]] std::vector<candidate> take( unsigned threads );

    private:
        std::vector<candidate> m_held;
        std::vector<candidate> m_joined; // in any order
        // Infinite if none are waiting.
        double m_largest_usual_radius = std::numeric_limits<double>::infinity();
    };
} // namespace tetramesh::refine
