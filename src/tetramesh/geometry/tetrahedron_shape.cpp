#include "tetramesh/geometry/tetrahedron_shape.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

namespace tetramesh::geometry
{
    namespace
    {
        constexpr double rad_to_deg = 180.0 / std::numbers::pi;
    }

    tetrahedron_edges edges_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        const std::array<point3d, 4> p{ a, b, c, d };
        tetrahedron_edges e{ sub( b, a ), sub( c, a ), sub( d, a ), {}, 0, 0, 0 };
        e.ac_x_ad = cross( e.ac, e.ad );
        e.volume = dot( e.ab, e.ac_x_ad ) / 6.0;
        double shortest2 = std::numeric_limits<double>::infinity(), longest2 = 0;
        for ( std::size_t i = 0; i < 4; ++i )
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                const point3d ij = sub( p[ j ], p[ i ] );
                const double l2 = dot( ij, ij );
                shortest2 = std::min( shortest2, l2 );
                longest2 = std::max( longest2, l2 );
            }
        e.shortest = std::sqrt( shortest2 );
        e.longest = std::sqrt( longest2 );
        return e;
    }

    // | |b|^2 ( c x d ) + |c|^2 ( d x b ) + |d|^2 ( b x c ) | / | 2 b . ( c x d ) |,
    // relative to a.
    double circumradius_of( const tetrahedron_edges& e )
    {
        const point3d &cd = e.ac_x_ad, db = cross( e.ad, e.ab ), bc = cross( e.ab, e.ac );
        const double den = 2.0 * dot( e.ab, cd );
        const double lb = dot( e.ab, e.ab ), lc = dot( e.ac, e.ac ), ld = dot( e.ad, e.ad );
        const point3d center{ ( lb * cd[ 0 ] + lc * db[ 0 ] + ld * bc[ 0 ] ) / den,
                              ( lb * cd[ 1 ] + lc * db[ 1 ] + ld * bc[ 1 ] ) / den,
                              ( lb * cd[ 2 ] + lc * db[ 2 ] + ld * bc[ 2 ] ) / den };
        return length( center );
    }

    // Between the half-planes through the other two corners.
    std::array<std::array<double, 2>, 6> dihedral_directions( const std::array<point3d, 4>& p )
    {
        static constexpr std::size_t edges[ 6 ][ 4 ] = { { 0, 1, 2, 3 }, { 0, 2, 1, 3 }, { 0, 3, 1, 2 },
                                                         { 1, 2, 0, 3 }, { 1, 3, 0, 2 }, { 2, 3, 0, 1 } };
        std::array<std::array<double, 2>, 6> out{};
        for ( std::size_t k = 0; k < 6; ++k )
        {
            const auto& e = edges[ k ];
            const point3d ev = sub( p[ e[ 1 ] ], p[ e[ 0 ] ] );
            const point3d n1 = cross( ev, sub( p[ e[ 2 ] ], p[ e[ 0 ] ] ) );
            const point3d n2 = cross( ev, sub( p[ e[ 3 ] ], p[ e[ 0 ] ] ) );
            out[ k ] = { length( cross( n1, n2 ) ), dot( n1, n2 ) };
        }
        return out;
    }

    size_shape size_shape_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        const tetrahedron_edges e = edges_of( a, b, c, d );
        if ( !( e.volume > 0 ) ) return { std::numeric_limits<double>::infinity(), e.longest };
        return { circumradius_of( e ) / e.shortest, e.longest };
    }

    double min_dihedral_of( const point3d& a, const point3d& b, const point3d& c, const point3d& d )
    {
        smallest_dihedral smallest;
        smallest.include( { a, b, c, d } );
        return smallest.degrees();
    }

    void smallest_dihedral::include( const std::array<point3d, 4>& p )
    {
        const double volume = dot( sub( p[ 1 ], p[ 0 ] ), triangle_normal( p[ 0 ], p[ 2 ], p[ 3 ] ) ) / 6.0;
        if ( !( volume > 0 ) )
        {
            m_degrees = 0;
            return;
        }
        for ( const auto& [ y, x ] : dihedral_directions( p ) )
        {
            // Most angles are clearly larger, which needs no arctangent.
            if ( y * m_cos - x * m_sin > 1e-12 * ( y + std::fabs( x ) ) ) continue;
            const double angle = std::atan2( y, x );
            if ( !( angle * rad_to_deg < m_degrees ) ) continue;
            m_degrees = angle * rad_to_deg;
            m_cos = std::cos( angle );
            m_sin = std::sin( angle );
        }
    }
} // namespace tetramesh::geometry
