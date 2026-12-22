#pragma once
// Finds the vertices that encroach on a subsegment or subfacet, so that it has to be
// split.

#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/refinement_state.hpp"
#include "tetramesh/support/flat_hash_map.hpp"

#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    class encroachment
    {
    public:
        encroachment( const refinement_state& state, const constraint_table& constraints )
            : m_state( state ), m_mesh( state.mesh ), m_constraints( constraints )
        {
        }

        /// t contains it: where a query starts.
        void hint( std::uint64_t edge, index_t t );
        void hint( const triple& face, index_t t );

        [[nodiscard]] bool edge_encroached( index_t u, index_t v );
        [[nodiscard]] bool face_encroached( const triple& f );
        [[nodiscard]] bool encroaches( const vec& w, index_t u, index_t v ) const
        {
            return encroaches_segment( w, m_mesh.position( u ), m_mesh.position( v ) );
        }

    private:
        // Interior points only, and none of a given mesh. Points on the surface across a
        // thin layer would make both sides split each other.
        bool counts_for_edge( index_t w ) const;
        // Also the far vertices of adjacent subfacets, which curved surfaces need.
        bool counts_for_face( index_t w, const triple& f ) const;
        // Angle at ab between the half-planes through c and w.
        double wedge_angle_deg( index_t a, index_t b, index_t c, index_t w ) const;
        // The finite tetrahedra around uv; false if the hint is out of date.
        bool edge_ring( index_t u, index_t v, std::vector<index_t>& out ) const;
        // The finite tetrahedra at face f.
        bool face_pair( const triple& f, std::vector<index_t>& out ) const;

        const refinement_state& m_state;
        const working_mesh& m_mesh;
        const constraint_table& m_constraints;
        support::flat_hash_map<std::uint64_t, index_t, support::mix_hash> m_edge_hint;
        support::flat_hash_map<triple, index_t, triple_hash> m_face_hint;
        std::vector<index_t> m_around;
    };
} // namespace tetramesh::refine
