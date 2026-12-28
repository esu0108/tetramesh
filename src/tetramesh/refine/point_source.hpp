#pragma once

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/refine/input_facets.hpp"
#include "tetramesh/refine/refinement_region.hpp"

namespace tetramesh::refine
{
    /// Creates the new points. In a parallel round, they belong to the region at once.
    class point_source
    {
    public:
        /// region: nullptr outside rounds.
        point_source( constrained_mesh& mesh, refinement_region* region )
            : m_points( mesh.points( region != nullptr ? region->access.region.context : nullptr ) ), m_region( region )
        {
        }

        [[nodiscard]] bool available( geometry::point_kind kind ) const { return m_points.available( kind ); }

        // invalid_index if the point is not valid.
        [[nodiscard]] index_t add_interior( const vec& p ) { return claimed( m_points.add_interior( p ) ); }
        [[nodiscard]] index_t add_on_segment( const input_segment& segment, double t )
        {
            return claimed( m_points.add_on_segment( segment, t ) );
        }
        [[nodiscard]] index_t add_on_facet( const facet_position& at )
        {
            return claimed( m_points.add_on_facet( at.triangle, at.parameters.t, at.parameters.s ) );
        }
        /// Not inserted into the mesh yet.
        void remove_last() { m_points.remove_last(); }

    private:
        index_t claimed( index_t p )
        {
            if ( m_region == nullptr || p == invalid_index ) return p;
            const rounds::round_region& region = m_region->access.region;
            ( *region.vertex_region )[ p ] = region.id;
            return p;
        }

        delaunay::point_editor m_points;
        refinement_region* m_region;
    };
} // namespace tetramesh::refine
