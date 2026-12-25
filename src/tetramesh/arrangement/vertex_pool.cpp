#include "tetramesh/arrangement/vertex_pool.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <cmath>
#include <stdexcept>

namespace tetramesh::arrangement
{
    vertex_pool::vertex_pool( std::vector<geometry::point3d>& points, const std::vector<index_t>& known,
                              double distance )
        : m_points( points ), m_distance( distance )
    {
        for ( const index_t v : known ) m_cells[ cell( points[ v ], 0, 0, 0 ) ].push_back( v );
    }

    index_t vertex_pool::add( const geometry::point3d& p )
    {
        index_t nearest = invalid_index;
        double nearest2 = m_distance * m_distance;
        for ( int dx = -1; dx <= 1; ++dx )
            for ( int dy = -1; dy <= 1; ++dy )
                for ( int dz = -1; dz <= 1; ++dz )
                {
                    const auto found = m_cells.find( cell( p, dx, dy, dz ) );
                    if ( found == m_cells.end() ) continue;
                    for ( const index_t v : found->second )
                    {
                        const double d2 = geometry::point_distance2( p, m_points[ v ] );
                        if ( d2 > nearest2 || ( d2 == nearest2 && v >= nearest ) ) continue;
                        nearest2 = d2;
                        nearest = v;
                    }
                }
        if ( nearest != invalid_index ) return nearest;
        if ( m_points.size() >= invalid_index ) throw std::length_error( "vertex_pool: too many vertices" );
        const auto v = static_cast<index_t>( m_points.size() );
        m_points.push_back( p );
        m_cells[ cell( p, 0, 0, 0 ) ].push_back( v );
        return v;
    }

    // Different cells can have the same number: only more points to compare.
    std::uint64_t vertex_pool::cell( const geometry::point3d& p, int dx, int dy, int dz ) const
    {
        const auto place = [ & ]( std::size_t k, int shift )
        {
            return static_cast<std::uint64_t>( static_cast<std::int64_t>( std::floor( p[ k ] / m_distance ) ) + shift );
        };
        std::uint64_t h = place( 0, dx );
        h = h * 0x9E3779B97F4A7C15ull ^ place( 1, dy );
        return h * 0x9E3779B97F4A7C15ull ^ place( 2, dz );
    }
} // namespace tetramesh::arrangement
