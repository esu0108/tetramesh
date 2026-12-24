#include "tetramesh/surface/patch_displacement.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace tetramesh::surface
{
    using geometry::point3d;

    namespace
    {
        // Relative to the plane of the projection.
        struct flat_point
        {
            double x;
            double y;
            double height;
        };

        class projection
        {
        public:
            projection( const point3d& origin, const point3d& normal ) : m_origin( origin ), m_normal( normal )
            {
                std::size_t k = 0;
                for ( std::size_t i = 1; i < 3; ++i )
                    if ( std::fabs( normal[ i ] ) < std::fabs( normal[ k ] ) ) k = i;
                point3d axis{ 0, 0, 0 };
                axis[ k ] = 1;
                const point3d u = geometry::cross( normal, axis );
                m_u = geometry::scale( u, 1 / geometry::length( u ) );
                m_v = geometry::cross( normal, m_u );
            }

            [[nodiscard]] flat_point operator()( const point3d& p ) const
            {
                const point3d d = geometry::sub( p, m_origin );
                return { geometry::dot( d, m_u ), geometry::dot( d, m_v ), geometry::dot( d, m_normal ) };
            }

        private:
            point3d m_origin;
            point3d m_normal;
            point3d m_u;
            point3d m_v;
        };

        // Twice the signed area.
        double area( const flat_point& a, const flat_point& b, const flat_point& c )
        {
            return ( b.x - a.x ) * ( c.y - a.y ) - ( b.y - a.y ) * ( c.x - a.x );
        }

        // Between the segments pq and rs where they cross in the plane; 0 if they do not.
        double height_between( const flat_point& p, const flat_point& q, const flat_point& r, const flat_point& s )
        {
            const double at_p = area( r, s, p ), at_q = area( r, s, q );
            const double at_r = area( p, q, r ), at_s = area( p, q, s );
            if ( !( at_p * at_q < 0 && at_r * at_s < 0 ) ) return 0;
            const double t = at_p / ( at_p - at_q ), u = at_r / ( at_r - at_s );
            return std::fabs( p.height + t * ( q.height - p.height ) - r.height - u * ( s.height - r.height ) );
        }

        // Between p and the triangle abc above or below it; nothing outside.
        std::optional<double> height_over( const flat_point& p, const flat_point& a, const flat_point& b,
                                           const flat_point& c )
        {
            const double wa = area( b, c, p ), wb = area( c, a, p ), wc = area( a, b, p );
            if ( wa < 0 || wb < 0 || wc < 0 ) return std::nullopt;
            return std::fabs( p.height - ( wa * a.height + wb * b.height + wc * c.height ) / ( wa + wb + wc ) );
        }
    } // namespace

    std::optional<displacement> exchange_displacement( const point3d& a, const point3d& b, const point3d& c,
                                                       const point3d& d )
    {
        // The sum of the area vectors of the two triangles.
        const auto normal = geometry::unit_vector( geometry::cross( geometry::sub( b, a ), geometry::sub( c, d ) ) );
        if ( !normal ) return std::nullopt;
        const projection project( a, *normal );
        const flat_point pa = project( a ), pb = project( b ), pc = project( c ), pd = project( d );
        if ( !( area( pa, pb, pc ) > 0 && area( pb, pa, pd ) > 0 && area( pc, pd, pb ) > 0 && area( pd, pc, pa ) > 0 ) )
            return std::nullopt;
        return displacement{ height_between( pa, pb, pc, pd ), *normal };
    }

    std::optional<displacement> removal_displacement( const point3d& center, std::span<const point3d> ring )
    {
        const std::size_t n = ring.size();
        point3d sum{ 0, 0, 0 };
        for ( std::size_t i = 0; i < n; ++i )
            sum = geometry::add( sum, geometry::cross( geometry::sub( ring[ i ], center ),
                                                       geometry::sub( ring[ ( i + 1 ) % n ], center ) ) );
        const auto normal = geometry::unit_vector( sum );
        if ( !normal ) return std::nullopt;
        const projection project( center, *normal );
        const flat_point middle = project( center );
        std::vector<flat_point> flat( n );
        std::transform( ring.begin(), ring.end(), flat.begin(), project );
        for ( std::size_t i = 0; i < n; ++i )
            if ( !( area( middle, flat[ i ], flat[ ( i + 1 ) % n ] ) > 0 ) ) return std::nullopt;
        for ( std::size_t i = 1; i + 1 < n; ++i )
            if ( !( area( flat[ 0 ], flat[ i ], flat[ i + 1 ] ) > 0 ) ) return std::nullopt;

        // The distance is linear between the points where edges end or cross.
        std::optional<double> distance;
        for ( std::size_t i = 1; i + 1 < n && !distance; ++i )
            distance = height_over( middle, flat[ 0 ], flat[ i ], flat[ i + 1 ] );
        if ( !distance ) return std::nullopt;
        for ( std::size_t i = 1; i < n; ++i )
            for ( std::size_t k = 2; k + 1 < n; ++k )
                if ( i != k )
                    distance = std::max( *distance, height_between( middle, flat[ i ], flat[ 0 ], flat[ k ] ) );
        return displacement{ *distance, *normal };
    }
} // namespace tetramesh::surface
