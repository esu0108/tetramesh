#pragma once

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/refine/given_up.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    /// Which subsegments and subfacets a step may split: constraints that are neither given up
    /// nor being split already.
    class splittable_constraints
    {
    public:
        splittable_constraints( const constraint_table& constraints, const given_up& skipped )
            : m_constraints( constraints ), m_skipped( skipped )
        {
        }

        [[nodiscard]] bool operator()( std::uint64_t edge ) const
        {
            return m_constraints.has_edge( edge ) && !m_skipped.contains( edge ) &&
                   std::find( m_being_split.begin(), m_being_split.end(), edge ) == m_being_split.end();
        }
        [[nodiscard]] bool operator()( const triple& face ) const
        {
            return m_constraints.has_face( face ) && !m_skipped.contains( face );
        }

        /// While it exists, the subsegment is being split. Others may have to be split before it,
        /// but these do not wait for it in turn.
        class split_in_progress
        {
        public:
            split_in_progress( splittable_constraints& all, std::uint64_t edge ) : m_all( all )
            {
                m_all.m_being_split.push_back( edge );
            }
            ~split_in_progress() { m_all.m_being_split.pop_back(); }
            split_in_progress( const split_in_progress& ) = delete;
            split_in_progress& operator=( const split_in_progress& ) = delete;

        private:
            splittable_constraints& m_all;
        };

    private:
        const constraint_table& m_constraints;
        const given_up& m_skipped;
        std::vector<std::uint64_t> m_being_split;
    };
} // namespace tetramesh::refine
