#include "tetramesh/refine/feature_size.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    using geometry::segment_distance2;

    namespace
    {
        // Squared.
        double triangle_distance2( const vec& p, const vec& a, const vec& b, const vec& c )
        {
            const vec ab = sub( b, a ), ac = sub( c, a ), ap = sub( p, a );
            const vec n = cross( ab, ac );
            const double nn = dot( n, n );
            if ( nn > 0 )
            {
                // Barycentric coordinates of the projection.
                const double u = dot( cross( ab, ap ), n ) / nn; // of c
                const double w = dot( cross( ap, ac ), n ) / nn; // of b
                if ( u >= 0 && w >= 0 && u + w <= 1 )
                {
                    const double h = dot( ap, n );
                    return h * h / nn;
                }
            }
            return std::min(
                { segment_distance2( p, a, b ), segment_distance2( p, b, c ), segment_distance2( p, c, a ) } );
        }
    } // namespace

    feature_field::feature_field( const geometry::point_store& store, std::span<const index_t> triangles )
        : m_store( &store ), m_triangles( triangles )
    {
        const std::size_t nt = triangles.size() / 3;
        if ( nt == 0 ) return;
        // Cells of about the size of a triangle, at most 2^21.
        geometry::bounding_box box;
        double area = 0;
        for ( std::size_t t = 0; t < nt; ++t )
        {
            const vec a = point( triangles[ 3 * t ] ), b = point( triangles[ 3 * t + 1 ] ),
                      c = point( triangles[ 3 * t + 2 ] );
            for ( const vec& q : { a, b, c } ) box.include( q );
            const vec cr = cross( sub( b, a ), sub( c, a ) );
            area += 0.5 * length( cr );
        }
        m_lo = box.lo;
        const double extent = box.extent();
        m_cell = std::sqrt( area / static_cast<double>( nt ) );
        if ( !( m_cell > 0 ) || !std::isfinite( m_cell ) ) m_cell = extent > 0 ? extent : 1.0;
        for ( bool fits = false; !fits; )
        {
            std::size_t cells = 1;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                m_dim[ k ] = static_cast<std::size_t>( std::min( ( box.hi[ k ] - m_lo[ k ] ) / m_cell, 1e6 ) ) + 1;
                cells *= m_dim[ k ];
            }
            fits = cells <= ( std::size_t{ 1 } << 21 );
            if ( !fits ) m_cell *= 1.26; // halves the number of cells
        }
        m_first.assign( m_dim[ 0 ] * m_dim[ 1 ] * m_dim[ 2 ] + 1, 0 );
        auto for_cells = [ & ]( std::size_t t, auto&& f )
        {
            std::array<std::size_t, 3> c0{}, c1{};
            for ( std::size_t k = 0; k < 3; ++k )
            {
                double a = std::numeric_limits<double>::infinity(), b = -a;
                for ( std::size_t j = 0; j < 3; ++j )
                {
                    const double x = point( triangles[ 3 * t + j ] )[ k ];
                    a = std::min( a, x );
                    b = std::max( b, x );
                }
                c0[ k ] = cell_of( a, k );
                c1[ k ] = cell_of( b, k );
            }
            for ( std::size_t z = c0[ 2 ]; z <= c1[ 2 ]; ++z )
                for ( std::size_t y = c0[ 1 ]; y <= c1[ 1 ]; ++y )
                    for ( std::size_t x = c0[ 0 ]; x <= c1[ 0 ]; ++x ) f( ( z * m_dim[ 1 ] + y ) * m_dim[ 0 ] + x );
        };
        for ( std::size_t t = 0; t < nt; ++t )
            for_cells( t,
                       [ & ]( std::size_t c )
                       {
                           ++m_first[ c + 1 ];
                       } );
        for ( std::size_t c = 1; c < m_first.size(); ++c ) m_first[ c ] += m_first[ c - 1 ];
        m_items.resize( m_first.back() );
        std::vector<std::uint32_t> next( m_first.begin(), m_first.end() - 1 );
        for ( std::size_t t = 0; t < nt; ++t )
            for_cells( t,
                       [ & ]( std::size_t c )
                       {
                           m_items[ next[ c ]++ ] = static_cast<std::uint32_t>( t );
                       } );
    }

    std::size_t feature_field::cell_of( double x, std::size_t k ) const
    {
        const double f = std::floor( ( x - m_lo[ k ] ) / m_cell );
        return static_cast<std::size_t>( std::clamp( f, 0.0, static_cast<double>( m_dim[ k ] - 1 ) ) );
    }

    template <typename Distance2>
    std::pair<double, std::uint32_t> feature_field::nearest( const vec& p, double limit, Distance2&& distance2 ) const
    {
        double best = std::numeric_limits<double>::infinity();
        std::uint32_t which = std::numeric_limits<std::uint32_t>::max();
        if ( m_items.empty() ) return { best, which };
        // Distance from p to the grid.
        double outside = 0;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const double below = m_lo[ k ] - p[ k ];
            const double above = p[ k ] - ( m_lo[ k ] + m_cell * static_cast<double>( m_dim[ k ] ) );
            outside = std::max( { outside, below, above } );
        }
        const std::array<std::size_t, 3> c{ cell_of( p[ 0 ], 0 ), cell_of( p[ 1 ], 1 ), cell_of( p[ 2 ], 2 ) };
        const std::size_t far = std::max( { m_dim[ 0 ], m_dim[ 1 ], m_dim[ 2 ] } );
        // A triangle is in several cells, but measured once.
        thread_local std::vector<std::uint32_t> seen;
        thread_local std::uint32_t epoch = 0;
        if ( seen.size() < m_triangles.size() / 3 ) seen.assign( m_triangles.size() / 3, 0 );
        if ( ++epoch == 0 )
        {
            std::fill( seen.begin(), seen.end(), 0u );
            epoch = 1;
        }
        for ( std::size_t r = 0; r <= far; ++r )
        {
            const auto lo_of = [ & ]( std::size_t k )
            {
                return c[ k ] >= r ? c[ k ] - r : 0;
            };
            const auto hi_of = [ & ]( std::size_t k )
            {
                return std::min( c[ k ] + r, m_dim[ k ] - 1 );
            };
            auto visit = [ & ]( std::size_t x, std::size_t y, std::size_t z )
            {
                const std::size_t ci = ( z * m_dim[ 1 ] + y ) * m_dim[ 0 ] + x;
                for ( std::uint32_t i = m_first[ ci ]; i < m_first[ ci + 1 ]; ++i )
                {
                    const std::uint32_t t = m_items[ i ];
                    if ( seen[ t ] == epoch ) continue;
                    seen[ t ] = epoch;
                    const double d = distance2( t );
                    if ( d < best || ( d == best && t < which ) )
                    {
                        best = d;
                        which = t;
                    }
                }
            };
            // The cells at distance r from c only: whole rows at the ends of y or z, else
            // the two ends of the row.
            for ( std::size_t z = lo_of( 2 ); z <= hi_of( 2 ); ++z )
            {
                const std::size_t dz = z > c[ 2 ] ? z - c[ 2 ] : c[ 2 ] - z;
                for ( std::size_t y = lo_of( 1 ); y <= hi_of( 1 ); ++y )
                {
                    const std::size_t dy = y > c[ 1 ] ? y - c[ 1 ] : c[ 1 ] - y;
                    if ( dz == r || dy == r )
                    {
                        for ( std::size_t x = lo_of( 0 ); x <= hi_of( 0 ); ++x ) visit( x, y, z );
                    }
                    else
                    {
                        if ( c[ 0 ] >= r ) visit( c[ 0 ] - r, y, z );
                        if ( r > 0 && c[ 0 ] + r < m_dim[ 0 ] ) visit( c[ 0 ] + r, y, z );
                    }
                }
            }
            // A triangle not seen yet is at least r cells away.
            const double reach = static_cast<double>( r ) * m_cell + outside;
            if ( best <= reach * reach || reach >= limit ) break;
        }
        return { best, which };
    }

    std::vector<double> feature_field::at_input_vertices( unsigned threads ) const
    {
        const std::size_t n = m_store->input_count();
        std::vector<double> out( n, std::numeric_limits<double>::infinity() );
        std::vector<char> used( n, 0 );
        for ( const index_t v : m_triangles )
            if ( v < n ) used[ v ] = 1;
        support::parallel_for( n, 256, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( std::size_t v = begin; v < end; ++v )
                                   {
                                       if ( !used[ v ] ) continue;
                                       const vec p = point( static_cast<index_t>( v ) );
                                       const auto found = nearest(
                                           p, std::numeric_limits<double>::infinity(),
                                           [ & ]( std::uint32_t t )
                                           {
                                               const index_t* tri = &m_triangles[ 3 * std::size_t{ t } ];
                                               // The edge opposite v also belongs to
                                               // another triangle.
                                               if ( tri[ 0 ] == v || tri[ 1 ] == v || tri[ 2 ] == v )
                                                   return std::numeric_limits<double>::infinity();
                                               return triangle_distance2( p, point( tri[ 0 ] ), point( tri[ 1 ] ),
                                                                          point( tri[ 2 ] ) );
                                           } );
                                       out[ v ] = std::sqrt( found.first );
                                   }
                               } );
        return out;
    }

    index_t feature_field::nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const
    {
        const auto found =
            nearest( p, std::numeric_limits<double>::infinity(),
                     [ & ]( std::uint32_t t )
                     {
                         if ( !accept( t ) ) return std::numeric_limits<double>::infinity();
                         const index_t* tri = &m_triangles[ 3 * std::size_t{ t } ];
                         return triangle_distance2( p, point( tri[ 0 ] ), point( tri[ 1 ] ), point( tri[ 2 ] ) );
                     } );
        return std::isfinite( found.first ) ? index_t{ found.second } : invalid_index;
    }

    double feature_field::at( const vec& p, double limit ) const
    {
        auto distance2 = [ & ]( std::uint32_t t )
        {
            const index_t* tri = &m_triangles[ 3 * std::size_t{ t } ];
            return triangle_distance2( p, point( tri[ 0 ] ), point( tri[ 1 ] ), point( tri[ 2 ] ) );
        };
        const auto first = nearest( p, limit, distance2 );
        if ( first.second == std::numeric_limits<std::uint32_t>::max() || !( first.first < limit * limit ) )
            return std::numeric_limits<double>::infinity();
        const index_t* near = &m_triangles[ 3 * std::size_t{ first.second } ];
        const auto second = nearest( p, limit,
                                     [ & ]( std::uint32_t t )
                                     {
                                         const index_t* tri = &m_triangles[ 3 * std::size_t{ t } ];
                                         for ( std::size_t i = 0; i < 3; ++i )
                                             for ( std::size_t j = 0; j < 3; ++j )
                                                 if ( tri[ i ] == near[ j ] )
                                                     return std::numeric_limits<double>::infinity();
                                         return distance2( t );
                                     } );
        return std::sqrt( second.first );
    }
} // namespace tetramesh::refine
