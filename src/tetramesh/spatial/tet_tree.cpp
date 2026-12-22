#include "tetramesh/spatial/tet_tree.hpp"

#include "tetramesh/geometry/predicates.hpp"

#include <cmath>
#include <cstddef>
#include <utility>

namespace tetramesh::spatial
{
    using geometry::bounding_box;
    using geometry::point3d;

    namespace
    {
        // The predicates are exact only for 0 and larger values.
        double without_tiny( double c )
        {
            return std::fabs( c ) < geometry::min_abs_nonzero_coordinate ? 0.0 : c;
        }
    } // namespace

    tet_tree::tet_tree( std::vector<double> coordinates, std::vector<index_t> tetrahedra )
        : m_coordinates( std::move( coordinates ) ), m_tetrahedra( std::move( tetrahedra ) )
    {
        for ( double& c : m_coordinates ) c = without_tiny( c );
        const std::size_t nt = m_tetrahedra.size() / 4;
        std::vector<bounding_box> boxes( nt );
        std::vector<index_t> items;
        items.reserve( nt );
        for ( std::size_t t = 0; t < nt; ++t )
        {
            const auto id = static_cast<index_t>( t );
            const auto p = corners( id );
            if ( geometry::orient3d( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] ) != geometry::sign::positive ) continue;
            for ( const point3d& q : p ) boxes[ t ].include( q );
            items.push_back( id );
        }
        m_tree = box_tree( std::move( items ), boxes );
    }

    tet_tree::hit tet_tree::find( const point3d& point ) const
    {
        hit found;
        const point3d p{ without_tiny( point[ 0 ] ), without_tiny( point[ 1 ] ), without_tiny( point[ 2 ] ) };
        if ( !geometry::in_guaranteed_range( p ) ) return found;
        m_tree.traverse(
            [ & ]( const bounding_box& box )
            {
                return box.contains( p );
            },
            [ & ]( index_t t )
            {
                if ( t >= found.tetrahedron ) return true; // invalid_index is the largest value
                const auto c = corners( t );
                const auto location = geometry::locate_in_tetrahedron( p, c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
                if ( location.inside ) found = { t, location };
                return !location.strictly_inside( 4 );
            } );
        return found;
    }

    std::array<point3d, 4> tet_tree::corners( index_t t ) const
    {
        std::array<point3d, 4> p{};
        for ( std::size_t i = 0; i < 4; ++i )
            p[ i ] = geometry::point_at( m_coordinates, m_tetrahedra[ 4 * std::size_t{ t } + i ] );
        return p;
    }
} // namespace tetramesh::spatial
