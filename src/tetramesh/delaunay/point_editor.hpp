#pragma once
// Changes to the points of a triangulation. In a parallel round, new points take their
// ids from the block of the region.

#include "tetramesh/delaunay/triangulation.hpp"

namespace tetramesh::delaunay
{
    class point_editor
    {
    public:
        /// region: nullptr outside rounds.
        explicit point_editor( triangulation& tr, triangulation::region_context* region = nullptr )
            : m_store( tr.m_store ), m_block( region != nullptr ? &region->points : nullptr )
        {
        }

        /// Whether the block has room for a point of this kind.
        [[nodiscard]] bool available( geometry::point_kind kind ) const
        {
            if ( m_block == nullptr ) return true;
            return m_block->next < m_block->end &&
                   ( kind != geometry::point_kind::segment || m_block->segment_next < m_block->segment_end ) &&
                   ( kind != geometry::point_kind::facet || m_block->facet_next < m_block->facet_end );
        }

        // A new point that is not in the triangulation yet; invalid_index if it is not
        // valid.
        [[nodiscard]] index_t add_interior( const point3d& p )
        {
            return m_block == nullptr ? m_store.add_explicit( p ) : m_store.add_explicit_in( *m_block, p );
        }
        [[nodiscard]] index_t add_on_segment( const std::array<index_t, 2>& segment, double t )
        {
            const auto [ a, b ] = segment;
            return m_block == nullptr ? m_store.add_implicit( a, b, t ) : m_store.add_implicit_in( *m_block, a, b, t );
        }
        [[nodiscard]] index_t add_on_facet( const std::array<index_t, 3>& triangle, double t, double s )
        {
            const auto [ a, b, c ] = triangle;
            return m_block == nullptr ? m_store.add_facet_point( a, b, c, t, s )
                                      : m_store.add_facet_point_in( *m_block, a, b, c, t, s );
        }
        /// Removes the point just added.
        void remove_last() noexcept
        {
            if ( m_block == nullptr )
                m_store.pop_back();
            else
                m_store.remove_last_in( *m_block );
        }

        // Moves a vertex; false if the position is not valid for it. The caller must
        // check that the tetrahedra around it stay positively oriented.
        [[nodiscard]] bool move_interior( index_t v, const point3d& p ) noexcept
        {
            return m_store.move_interior( v, p );
        }
        [[nodiscard]] bool move_on_segment( index_t v, double t ) { return m_store.move_segment_point( v, t ); }
        [[nodiscard]] bool move_on_facet( index_t v, double t, double s )
        {
            return m_store.move_facet_point( v, t, s );
        }

        /// The point must be in no tetrahedron.
        void remove( index_t v ) noexcept { m_store.remove( v ); }

    private:
        geometry::point_store& m_store;
        geometry::point_block* m_block;
    };
} // namespace tetramesh::delaunay
