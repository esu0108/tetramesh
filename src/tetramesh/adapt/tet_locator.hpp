#pragma once

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <vector>

namespace tetramesh::remesh
{
    // Finds the tetrahedron of a mesh containing a point (approximately, near faces) or
    // else one near it. Faster than spatial::tet_tree, which is exact. Safe for concurrent
    // use.
    class tet_locator
    {
    public:
        tet_locator( std::span<const double> coordinates, std::span<const index_t> tetrahedra )
            : m_xyz( coordinates ), m_tets( tetrahedra )
        {
            if ( m_tets.size() < 4 ) return;
            init_tetrahedra();
            init_grid();
        }

        [[nodiscard]] index_t locate( const geometry::point3d& p ) const
        {
            if ( m_items.empty() ) return invalid_index;
            std::array<std::size_t, 3> c{};
            for ( std::size_t k = 0; k < 3; ++k ) c[ k ] = cell_of( p[ k ], k );
            index_t inside = invalid_index;
            index_t nearest = invalid_index;
            double best = std::numeric_limits<double>::infinity();
            for ( std::size_t ring = 0; ring <= 1 && inside == invalid_index; ++ring )
            {
                for_cells( c, ring,
                           [ & ]( std::size_t cell )
                           {
                               for ( std::uint32_t i = m_first[ cell ]; i < m_first[ cell + 1 ]; ++i )
                               {
                                   const auto t = static_cast<index_t>( m_items[ i ] );
                                   if ( ring == 0 && t < inside && contains( t, p ) ) inside = t;
                                   const double* m = &m_centroids[ 3 * std::size_t{ t } ];
                                   const double d = ( m[ 0 ] - p[ 0 ] ) * ( m[ 0 ] - p[ 0 ] ) +
                                                    ( m[ 1 ] - p[ 1 ] ) * ( m[ 1 ] - p[ 1 ] ) +
                                                    ( m[ 2 ] - p[ 2 ] ) * ( m[ 2 ] - p[ 2 ] );
                                   if ( d < best || ( d == best && t < nearest ) )
                                   {
                                       best = d;
                                       nearest = t;
                                   }
                               }
                           } );
            }
            return inside != invalid_index ? inside : nearest;
        }

    private:
        using point = geometry::point3d;

        void init_tetrahedra()
        {
            const std::size_t nt = m_tets.size() / 4;
            m_planes.resize( 16 * nt );
            m_centroids.resize( 3 * nt );
            for ( std::size_t t = 0; t < nt; ++t )
            {
                const auto p = corners( t );
                for ( std::size_t i = 0; i < 4; ++i ) set_plane( &m_planes[ 16 * t + 4 * i ], p, i );
                for ( std::size_t k = 0; k < 3; ++k )
                    m_centroids[ 3 * t + k ] = 0.25 * ( p[ 0 ][ k ] + p[ 1 ][ k ] + p[ 2 ][ k ] + p[ 3 ][ k ] );
            }
        }

        // a x + b y + c z + d is the barycentric coordinate of corner i.
        static void set_plane( double* plane, const std::array<point, 4>& p, std::size_t i )
        {
            const point& a = p[ ( i + 1 ) % 4 ];
            const point& b = p[ ( i + 2 ) % 4 ];
            const point& q = p[ ( i + 3 ) % 4 ];
            const point n = geometry::cross( geometry::sub( b, a ), geometry::sub( q, a ) );
            const double d = -geometry::dot( n, a );
            const double at = geometry::dot( n, p[ i ] ) + d;
            const double s = at != 0 ? 1.0 / at : 0.0;
            for ( std::size_t k = 0; k < 3; ++k ) plane[ k ] = n[ k ] * s;
            plane[ 3 ] = d * s;
        }

        // About one tetrahedron per cell, at most 2^21 cells.
        void init_grid()
        {
            const std::size_t nt = m_tets.size() / 4;
            geometry::bounding_box box;
            double volume = 0;
            for ( std::size_t t = 0; t < nt; ++t )
            {
                const auto p = corners( t );
                volume += std::fabs( signed_volume6( p ) );
                for ( const point& q : p ) box.include( q );
            }
            m_lo = box.lo;
            const double cell =
                std::max( std::cbrt( std::max( volume, 1e-300 ) / static_cast<double>( nt ) ), box.extent() / 128.0 );
            m_cell = cell > 0 ? cell : 1.0;
            for ( std::size_t k = 0; k < 3; ++k )
                m_dim[ k ] = static_cast<std::size_t>( ( box.hi[ k ] - m_lo[ k ] ) / m_cell ) + 1;
            m_first.assign( m_dim[ 0 ] * m_dim[ 1 ] * m_dim[ 2 ] + 1, 0 );
            for ( std::size_t t = 0; t < nt; ++t )
                for_cells_of( t,
                              [ & ]( std::size_t c )
                              {
                                  ++m_first[ c + 1 ];
                              } );
            std::partial_sum( m_first.begin(), m_first.end(), m_first.begin() );
            m_items.resize( m_first.back() );
            std::vector<std::uint32_t> next = m_first;
            for ( std::size_t t = 0; t < nt; ++t )
                for_cells_of( t,
                              [ & ]( std::size_t c )
                              {
                                  m_items[ next[ c ]++ ] = static_cast<std::uint32_t>( t );
                              } );
        }

        template <typename F>
        void for_cells_of( std::size_t t, F&& f ) const
        {
            geometry::bounding_box box;
            for ( const point& q : corners( t ) ) box.include( q );
            std::array<std::size_t, 3> low{}, high{};
            for ( std::size_t k = 0; k < 3; ++k )
            {
                low[ k ] = cell_of( box.lo[ k ], k );
                high[ k ] = cell_of( box.hi[ k ], k );
            }
            for_box( low, high, f );
        }
        template <typename F>
        void for_box( const std::array<std::size_t, 3>& low, const std::array<std::size_t, 3>& high, F&& f ) const
        {
            for ( std::size_t z = low[ 2 ]; z <= high[ 2 ]; ++z )
                for ( std::size_t y = low[ 1 ]; y <= high[ 1 ]; ++y )
                    for ( std::size_t x = low[ 0 ]; x <= high[ 0 ]; ++x ) f( ( z * m_dim[ 1 ] + y ) * m_dim[ 0 ] + x );
        }

        std::array<point, 4> corners( std::size_t t ) const
        {
            std::array<point, 4> p{};
            for ( std::size_t i = 0; i < 4; ++i ) p[ i ] = geometry::point_at( m_xyz, m_tets[ 4 * t + i ] );
            return p;
        }
        static double signed_volume6( const std::array<point, 4>& p )
        {
            return geometry::dot( geometry::sub( p[ 1 ], p[ 0 ] ),
                                  geometry::cross( geometry::sub( p[ 2 ], p[ 0 ] ), geometry::sub( p[ 3 ], p[ 0 ] ) ) );
        }
        // With a small tolerance.
        bool contains( index_t t, const point& p ) const
        {
            const double* e = &m_planes[ 16 * std::size_t{ t } ];
            for ( std::size_t i = 0; i < 4; ++i, e += 4 )
                if ( !( e[ 0 ] * p[ 0 ] + e[ 1 ] * p[ 1 ] + e[ 2 ] * p[ 2 ] + e[ 3 ] >= -1e-12 ) ) return false;
            return true;
        }
        std::size_t cell_of( double x, std::size_t k ) const
        {
            const double f = ( x - m_lo[ k ] ) / m_cell;
            if ( !( f > 0 ) ) return 0;
            return std::min( static_cast<std::size_t>( f ), m_dim[ k ] - 1 );
        }
        template <typename F>
        void for_cells( const std::array<std::size_t, 3>& c, std::size_t ring, F&& f ) const
        {
            std::array<std::size_t, 3> low{}, high{};
            for ( std::size_t k = 0; k < 3; ++k )
            {
                low[ k ] = c[ k ] >= ring ? c[ k ] - ring : 0;
                high[ k ] = std::min( c[ k ] + ring, m_dim[ k ] - 1 );
            }
            for_box( low, high, f );
        }

        std::span<const double> m_xyz;
        std::span<const index_t> m_tets;
        point m_lo{};
        double m_cell = 1;
        std::array<std::size_t, 3> m_dim{ 1, 1, 1 };
        std::vector<std::uint32_t> m_first;
        std::vector<std::uint32_t> m_items;
        std::vector<double> m_planes;    // per tetrahedron 4 x (a, b, c, d)
        std::vector<double> m_centroids; // per tetrahedron x, y, z
    };
} // namespace tetramesh::remesh
