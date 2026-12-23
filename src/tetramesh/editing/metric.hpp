#pragma once

#include "tetramesh/editing/vectors.hpp"

#include <tetramesh/metric.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace tetramesh::editing
{
    /// Upper triangular R with M = R^T R: r00 r01 r02 r11 r12 r22.
    using metric_factor = std::array<double, 6>;

    /// False if m is not finite and positive definite.
    inline bool cholesky( const metric_tensor& m, metric_factor& r ) noexcept
    {
        for ( const double x : m )
            if ( !std::isfinite( x ) ) return false;
        const double scale = std::max( { m[ 0 ], m[ 1 ], m[ 2 ] } );
        if ( !( scale > 0 ) ) return false;
        const double eps = 1e-14 * scale;
        const double d0 = m[ 0 ];
        if ( !( d0 > eps ) ) return false;
        r[ 0 ] = std::sqrt( d0 );
        r[ 1 ] = m[ 3 ] / r[ 0 ];
        r[ 2 ] = m[ 5 ] / r[ 0 ];
        const double d1 = m[ 1 ] - r[ 1 ] * r[ 1 ];
        if ( !( d1 > eps ) ) return false;
        r[ 3 ] = std::sqrt( d1 );
        r[ 4 ] = ( m[ 4 ] - r[ 1 ] * r[ 2 ] ) / r[ 3 ];
        const double d2 = m[ 2 ] - r[ 2 ] * r[ 2 ] - r[ 4 ] * r[ 4 ];
        if ( !( d2 > eps ) ) return false;
        r[ 5 ] = std::sqrt( d2 );
        return true;
    }

    inline vec map_vector( const metric_factor& r, const vec& w ) noexcept
    {
        return { r[ 0 ] * w[ 0 ] + r[ 1 ] * w[ 1 ] + r[ 2 ] * w[ 2 ], r[ 3 ] * w[ 1 ] + r[ 4 ] * w[ 2 ],
                 r[ 5 ] * w[ 2 ] };
    }

    class metric_ref
    {
    public:
        explicit metric_ref( const metric_field& f ) noexcept : m_field( &f ) {}

        bool factor_at( const vec& p, metric_factor& r ) const { return cholesky( m_field->function( p ), r ); }

        /// With the metric at the midpoint; NaN where it is not valid.
        double length( const vec& a, const vec& b ) const
        {
            metric_factor r{};
            if ( !factor_at( scale( add( a, b ), 0.5 ), r ) ) return std::numeric_limits<double>::quiet_NaN();
            const vec d = map_vector( r, sub( b, a ) );
            return std::sqrt( dot( d, d ) );
        }

        /// Maps the corners by R of the metric at their centroid; false and no change
        /// where it is not valid.
        bool map( std::array<vec, 4>& c ) const
        {
            const vec centroid = scale( add( add( c[ 0 ], c[ 1 ] ), add( c[ 2 ], c[ 3 ] ) ), 0.25 );
            metric_factor r{};
            if ( !factor_at( centroid, r ) ) return false;
            const vec o = c[ 0 ];
            for ( vec& x : c ) x = map_vector( r, sub( x, o ) );
            return true;
        }

    private:
        const metric_field* m_field;
    };
} // namespace tetramesh::editing
