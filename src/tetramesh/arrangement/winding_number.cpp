#include "tetramesh/arrangement/winding_number.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace tetramesh::arrangement
{
    using geometry::point3d;

    winding_number::winding_number( std::span<const point3d> points, std::span<const support::triple> triangles,
                                    std::span<const int> weights )
        : m_points( points ), m_triangles( triangles ), m_weights( weights ), m_order( triangles.size() )
    {
        for ( const auto& [ a, b, c ] : triangles )
            m_centers.push_back( geometry::triangle_center( points[ a ], points[ b ], points[ c ] ) );
        std::iota( m_order.begin(), m_order.end(), index_t{ 0 } );
        if ( !m_order.empty() ) build( 0, m_order.size() );
    }

    void winding_number::build( std::size_t first, std::size_t last )
    {
        const std::size_t at = m_nodes.size();
        m_nodes.emplace_back();
        node n;
        n.first = first;
        n.last = last;
        geometry::bounding_box box;
        double area = 0;
        for ( std::size_t i = first; i < last; ++i )
        {
            const auto& [ a, b, c ] = m_triangles[ m_order[ i ] ];
            const point3d& center = m_centers[ m_order[ i ] ];
            const point3d normal =
                geometry::scale( geometry::triangle_normal( m_points[ a ], m_points[ b ], m_points[ c ] ), 0.5 );
            const double size = geometry::length( normal );
            area += size;
            n.center = geometry::add( n.center, geometry::scale( center, size ) );
            n.normal = geometry::add( n.normal, geometry::scale( normal, m_weights[ m_order[ i ] ] ) );
            box.include( center );
        }
        n.center = geometry::scale( n.center, 1 / area );
        for ( std::size_t i = first; i < last; ++i )
            for ( const index_t v : m_triangles[ m_order[ i ] ] )
                n.radius = std::max( n.radius, geometry::length( geometry::sub( m_points[ v ], n.center ) ) );
        constexpr std::size_t leaf_size = 8;
        if ( last - first > leaf_size )
        {
            std::size_t axis = 0;
            for ( std::size_t k = 1; k < 3; ++k )
                if ( box.hi[ k ] - box.lo[ k ] > box.hi[ axis ] - box.lo[ axis ] ) axis = k;
            const std::size_t middle = first + ( last - first ) / 2;
            const auto place = [ & ]( std::size_t i )
            {
                return m_order.begin() + static_cast<std::ptrdiff_t>( i );
            };
            std::nth_element( place( first ), place( middle ), place( last ),
                              [ & ]( index_t a, index_t b )
                              {
                                  return m_centers[ a ][ axis ] < m_centers[ b ][ axis ];
                              } );
            build( first, middle );
            n.right = m_nodes.size();
            build( middle, last );
        }
        m_nodes[ at ] = n;
    }

    // The solid angle over 4 pi (Van Oosterom and Strackee 1983).
    double winding_number::of_triangle( const point3d& p, index_t t ) const
    {
        const auto& [ a, b, c ] = m_triangles[ t ];
        const point3d x = geometry::sub( m_points[ a ], p ), y = geometry::sub( m_points[ b ], p ),
                      z = geometry::sub( m_points[ c ], p );
        const double lx = geometry::length( x ), ly = geometry::length( y ), lz = geometry::length( z );
        const double det = geometry::dot( x, geometry::cross( y, z ) );
        const double den =
            lx * ly * lz + geometry::dot( x, y ) * lz + geometry::dot( y, z ) * lx + geometry::dot( z, x ) * ly;
        return m_weights[ t ] * std::atan2( det, den ) / ( 2 * std::numbers::pi );
    }

    winding_number::both_sides winding_number::beside( std::size_t t ) const
    {
        // The triangle itself counts half there.
        const double others = without( m_centers[ t ], t ), half = 0.5 * m_weights[ t ];
        return { others + half, others - half };
    }

    double winding_number::without( const point3d& p, std::size_t skipped ) const
    {
        // Beyond this times the radius, a group is a dipole.
        constexpr double far = 4;
        double sum = 0;
        std::vector<std::size_t> pending;
        if ( !m_nodes.empty() ) pending.push_back( 0 );
        while ( !pending.empty() )
        {
            const std::size_t at = pending.back();
            pending.pop_back();
            const node& n = m_nodes[ at ];
            const point3d d = geometry::sub( n.center, p );
            const double distance = geometry::length( d );
            if ( distance > far * n.radius )
            {
                sum += geometry::dot( d, n.normal ) / ( 4 * std::numbers::pi * distance * distance * distance );
            }
            else if ( n.right == 0 )
            {
                for ( std::size_t i = n.first; i < n.last; ++i )
                    if ( m_order[ i ] != skipped ) sum += of_triangle( p, m_order[ i ] );
            }
            else
            {
                pending.push_back( at + 1 );
                pending.push_back( n.right );
            }
        }
        return sum;
    }
} // namespace tetramesh::arrangement
