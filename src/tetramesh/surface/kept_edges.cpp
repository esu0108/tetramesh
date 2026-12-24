#include "tetramesh/surface/kept_edges.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cstddef>

namespace tetramesh::surface
{
    using geometry::point3d;
    using support::triple;

    kept_edges::kept_edges( const editable_surface& surface, std::span<const std::int32_t> surface_ids,
                            double sharp_cosine, double narrow )
        : m_vertices( surface.vertex_count(), 0 )
    {
        const auto normal_of = [ & ]( const triple& t )
        {
            return geometry::triangle_normal( surface.point( t[ 0 ] ), surface.point( t[ 1 ] ),
                                              surface.point( t[ 2 ] ) );
        };
        const auto is_sharp = [ & ]( index_t a, index_t b, const triple& t, const triple& u )
        {
            const point3d nt = normal_of( t ), nu = normal_of( u );
            const double lt = geometry::length( nt ), lu = geometry::length( nu );
            const double edge = geometry::length( geometry::sub( surface.point( b ), surface.point( a ) ) );
            return geometry::dot( nt, nu ) < sharp_cosine * lt * lu && std::min( lt, lu ) > narrow * edge;
        };
        const auto is_kept = [ & ]( index_t a, index_t b, index_t t, index_t u )
        {
            if ( u == invalid_index ) return true;
            // From a to b in t, so from b to a in the other one.
            const triple& other = surface.triangle( u );
            const bool same_orientation = other[ ( support::place_of( other, b ) + 1 ) % 3 ] == a;
            return !same_orientation || ( !surface_ids.empty() && surface_ids[ t ] != surface_ids[ u ] ) ||
                   is_sharp( a, b, surface.triangle( t ), other );
        };
        for ( const auto& s : surface.segments() ) add( s[ 0 ], s[ 1 ] );
        for ( std::size_t i = 0; i < surface.triangle_count(); ++i )
        {
            const auto t = static_cast<index_t>( i );
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const index_t a = surface.triangle( t )[ k ], b = surface.triangle( t )[ ( k + 1 ) % 3 ];
                const index_t u = surface.neighbor( t, a, b );
                if ( u < t ) continue; // done
                if ( is_kept( a, b, t, u ) ) add( a, b );
            }
        }
    }

    void kept_edges::add( index_t a, index_t b )
    {
        m_edges.insert( support::edge_key( a, b ) );
        m_vertices[ a ] = m_vertices[ b ] = 1;
    }
} // namespace tetramesh::surface
