#include "tetramesh/arrangement/common_parts.hpp"

#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace tetramesh::arrangement
{
    using geometry::point3d;

    namespace
    {
        bool in_plane( const std::array<double, 3>& h )
        {
            return h[ 0 ] == 0 && h[ 1 ] == 0 && h[ 2 ] == 0;
        }

        bool apart( const std::array<double, 3>& h )
        {
            return ( h[ 0 ] > 0 && h[ 1 ] > 0 && h[ 2 ] > 0 ) || ( h[ 0 ] < 0 && h[ 1 ] < 0 && h[ 2 ] < 0 );
        }
    } // namespace

    common_parts::common_parts( working_surface& s, vertex_pool& pool )
        : m_surface( s ), m_pool( pool ), m_segments( s.triangles.size() )
    {
    }

    void common_parts::add( index_t t, index_t other )
    {
        const triple a = m_surface.triangles[ t ], b = m_surface.triangles[ other ];
        const heights of_a = heights_over( b, a ), of_b = heights_over( a, b );
        if ( in_plane( of_a ) || in_plane( of_b ) )
        {
            add_edges( t, a, b );
            add_edges( other, b, a );
            return;
        }
        if ( apart( of_a ) || apart( of_b ) ) return;
        std::vector<index_t> points;
        add_vertices( a, b, points );
        add_vertices( b, a, points );
        add_crossings( a, of_a, b, points );
        add_crossings( b, of_b, a, points );
        for ( std::size_t i = 0; i < 3; ++i )
            for ( std::size_t k = 0; k < 3; ++k )
                add_meeting( edge_of( a, i ), edge_of( b, k ), points );
        add_segment( t, points );
        add_segment( other, points );
    }

    common_parts::heights common_parts::heights_over( const triple& plane, const triple& t ) const
    {
        const auto normal = geometry::unit_vector( m_surface.normal( plane ) );
        heights out{};
        for ( std::size_t i = 0; i < 3 && normal; ++i )
        {
            const double h = geometry::dot( *normal, geometry::sub( at( t[ i ] ), at( plane[ 0 ] ) ) );
            if ( std::fabs( h ) > m_pool.distance() ) out[ i ] = h;
        }
        return out;
    }

    bool common_parts::is_on( const point3d& p, const triple& t ) const
    {
        return geometry::triangle_distance2( p, at( t[ 0 ] ), at( t[ 1 ] ), at( t[ 2 ] ) ) <= limit2();
    }

    bool common_parts::is_on( const point3d& p, const index_pair& e ) const
    {
        return geometry::segment_distance2( p, at( e[ 0 ] ), at( e[ 1 ] ) ) <= limit2();
    }

    void common_parts::add_edges( index_t t, const triple& a, const triple& b )
    {
        for ( std::size_t i = 0; i < 3; ++i )
        {
            const index_pair e = edge_of( b, i );
            std::vector<index_t> points;
            for ( const index_t v : e )
                if ( is_on( at( v ), a ) ) points.push_back( v );
            for ( const index_t v : a )
                if ( is_on( at( v ), e ) ) points.push_back( v );
            for ( std::size_t k = 0; k < 3; ++k ) add_meeting( e, edge_of( a, k ), points );
            add_segment( t, points );
        }
    }

    void common_parts::add_vertices( const triple& a, const triple& b, std::vector<index_t>& out ) const
    {
        for ( const index_t v : a )
            if ( is_on( at( v ), b ) ) out.push_back( v );
    }

    void common_parts::add_crossings( const triple& a, const heights& h, const triple& b, std::vector<index_t>& out )
    {
        for ( std::size_t i = 0; i < 3; ++i )
        {
            std::size_t from = i, to = ( i + 1 ) % 3;
            if ( h[ from ] * h[ to ] >= 0 ) continue;
            if ( a[ from ] > a[ to ] ) std::swap( from, to ); // for the same point in every triangle
            const double share = h[ from ] / ( h[ from ] - h[ to ] );
            const point3d p = geometry::add(
                at( a[ from ] ), geometry::scale( geometry::sub( at( a[ to ] ), at( a[ from ] ) ), share ) );
            if ( is_on( p, b ) ) out.push_back( m_pool.add( p ) );
        }
    }

    void common_parts::add_meeting( index_pair e, index_pair f, std::vector<index_t>& out )
    {
        std::sort( e.begin(), e.end() );
        std::sort( f.begin(), f.end() );
        if ( f < e ) std::swap( e, f );
        const point3d &a = at( e[ 0 ] ), &c = at( f[ 0 ] );
        const point3d ab = geometry::sub( at( e[ 1 ] ), a ), cd = geometry::sub( at( f[ 1 ] ), c );
        const point3d n = geometry::cross( ab, cd );
        const double nn = geometry::dot( n, n );
        constexpr double parallel = 1e-20; // the sine, squared
        if ( nn <= parallel * geometry::dot( ab, ab ) * geometry::dot( cd, cd ) ) return;
        const double share = geometry::dot( geometry::cross( geometry::sub( c, a ), cd ), n ) / nn;
        const point3d p = geometry::add( a, geometry::scale( ab, share ) );
        if ( is_on( p, e ) && is_on( p, f ) ) out.push_back( m_pool.add( p ) );
    }

    void common_parts::add_segment( index_t t, const std::vector<index_t>& points )
    {
        if ( points.empty() ) return;
        index_pair best{ points[ 0 ], points[ 0 ] };
        double best2 = 0;
        for ( const index_t u : points )
            for ( const index_t w : points )
            {
                const double d2 = geometry::point_distance2( at( u ), at( w ) );
                if ( d2 <= best2 ) continue;
                best2 = d2;
                best = { std::min( u, w ), std::max( u, w ) };
            }
        m_segments[ t ].push_back( best );
    }
} // namespace tetramesh::arrangement
