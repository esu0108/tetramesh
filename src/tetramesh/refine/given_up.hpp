#pragma once

#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/support/quad_set.hpp"

#include <cstdint>
#include <set>
#include <unordered_set>

namespace tetramesh::refine
{
    using namespace editing;

    /// Subsegments, subfacets and tetrahedra that are not tried again.
    class given_up
    {
    public:
        /// main: what the main loop gave up, which counts in a region too. nullptr for the
        /// main loop itself.
        explicit given_up( const given_up* main = nullptr ) : m_main( main ) {}

        [[nodiscard]] bool contains( std::uint64_t edge ) const
        {
            return m_edges.count( edge ) != 0 || ( m_main != nullptr && m_main->contains( edge ) );
        }
        [[nodiscard]] bool contains( const triple& face ) const
        {
            return m_faces.count( face ) != 0 || ( m_main != nullptr && m_main->contains( face ) );
        }
        /// v must be sorted.
        [[nodiscard]] bool contains( const tetrahedron_vertices& v ) const
        {
            return m_tetrahedra.contains( v ) || ( m_main != nullptr && m_main->contains( v ) );
        }
        void insert( std::uint64_t edge ) { m_edges.insert( edge ); }
        void insert( const triple& face ) { m_faces.insert( face ); }
        void insert( const tetrahedron_vertices& v ) { m_tetrahedra.insert( v ); }

        /// The longest edge of a tetrahedron is split at most once: false if that was tried.
        bool use_long_edge_try( const tetrahedron_vertices& v )
        {
            return ( m_main == nullptr || m_main->m_long_edge_tried.count( v ) == 0 ) &&
                   m_long_edge_tried.insert( v ).second;
        }
        /// That split was deferred and is still to be tried.
        void return_long_edge_try( const tetrahedron_vertices& v ) { m_long_edge_tried.erase( v ); }

        /// Adds what a region gave up.
        void merge( const given_up& region );

    private:
        const given_up* m_main;
        std::unordered_set<std::uint64_t> m_edges;
        std::set<triple> m_faces;
        support::quad_set m_tetrahedra;
        std::set<tetrahedron_vertices> m_long_edge_tried;
    };
} // namespace tetramesh::refine
