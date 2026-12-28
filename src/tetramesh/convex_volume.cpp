#include <tetramesh/convex_volume.hpp>

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>

namespace tetramesh
{
    using geometry::point3d;

    namespace
    {
        std::unexpected<error> invalid( const std::string& what )
        {
            return std::unexpected( error{ error_code::invalid_input, what } );
        }

        bool positive_finite( double x )
        {
            return std::isfinite( x ) && x > 0;
        }

        void add_side( convex_volume& volume, const point3d& normal, const point3d& on_side )
        {
            volume.sides.push_back( { normal, geometry::dot( normal, on_side ) } );
        }
    } // namespace

    result<convex_volume> box_volume( const std::array<double, 3>& min, const std::array<double, 3>& max )
    {
        if ( !geometry::is_finite( min ) || !geometry::is_finite( max ) || !( min[ 0 ] < max[ 0 ] ) ||
             !( min[ 1 ] < max[ 1 ] ) || !( min[ 2 ] < max[ 2 ] ) )
            return invalid( "box_volume: min and max must be finite, and min below max" );
        convex_volume box;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            point3d axis{ 0, 0, 0 };
            axis[ k ] = 1;
            add_side( box, axis, max );
            add_side( box, geometry::scale( axis, -1 ), min );
        }
        return box;
    }

    result<convex_volume> prism_volume( std::span<const std::array<double, 3>> polygon, double depth )
    {
        const std::size_t n = polygon.size();
        if ( n < 3 || !std::all_of( polygon.begin(), polygon.end(), geometry::is_finite ) )
            return invalid( "prism_volume: the polygon needs at least 3 finite corners" );
        if ( !positive_finite( depth ) ) return invalid( "prism_volume: depth must be finite and positive" );
        point3d sum{ 0, 0, 0 }, center{ 0, 0, 0 };
        for ( std::size_t i = 0; i < n; ++i )
        {
            const point3d a = geometry::sub( polygon[ i ], polygon[ 0 ] );
            const point3d b = geometry::sub( polygon[ ( i + 1 ) % n ], polygon[ 0 ] );
            sum = geometry::add( sum, geometry::cross( a, b ) );
            center = geometry::add( center, geometry::scale( polygon[ i ], 1.0 / static_cast<double>( n ) ) );
        }
        const auto normal = geometry::unit_vector( sum );
        if ( !normal ) return invalid( "prism_volume: the polygon has no area" );
        double size = 0;
        for ( const point3d& p : polygon ) size = std::max( size, geometry::length( geometry::sub( p, center ) ) );
        const double tolerance = 1e-6 * size;
        convex_volume prism;
        for ( std::size_t i = 0; i < n; ++i )
        {
            const point3d edge = geometry::sub( polygon[ ( i + 1 ) % n ], polygon[ i ] );
            const auto outward = geometry::unit_vector( geometry::cross( edge, *normal ) );
            if ( !outward ) return invalid( "prism_volume: two corners in a row are equal" );
            for ( const point3d& p : polygon )
                if ( geometry::dot( *outward, geometry::sub( p, polygon[ i ] ) ) > tolerance )
                    return invalid( "prism_volume: the polygon is not convex" );
            if ( std::fabs( geometry::dot( *normal, geometry::sub( polygon[ i ], center ) ) ) > tolerance )
                return invalid( "prism_volume: the polygon is not flat" );
            add_side( prism, *outward, polygon[ i ] );
        }
        add_side( prism, *normal, geometry::add( center, geometry::scale( *normal, depth ) ) );
        const point3d down = geometry::scale( *normal, -1 );
        add_side( prism, down, geometry::add( center, geometry::scale( down, depth ) ) );
        return prism;
    }

    result<convex_volume> cylinder_volume( const std::array<double, 3>& center, const std::array<double, 3>& axis,
                                           double radius, double depth, std::size_t corners )
    {
        const auto w = geometry::unit_vector( axis );
        if ( !w || !geometry::is_finite( center ) ) return invalid( "cylinder_volume: center or axis is invalid" );
        if ( !positive_finite( radius ) || !positive_finite( depth ) )
            return invalid( "cylinder_volume: radius and depth must be finite and positive" );
        if ( corners < 3 ) return invalid( "cylinder_volume: at least 3 corners are needed" );
        // Across the axis: from the coordinate axis farthest from it.
        std::size_t k = 0;
        for ( std::size_t i = 1; i < 3; ++i )
            if ( std::fabs( ( *w )[ i ] ) < std::fabs( ( *w )[ k ] ) ) k = i;
        point3d other{ 0, 0, 0 };
        other[ k ] = 1;
        const point3d u = *geometry::unit_vector( geometry::cross( *w, other ) );
        const point3d v = geometry::cross( *w, u );
        std::vector<point3d> circle;
        for ( std::size_t i = 0; i < corners; ++i )
        {
            const double angle = 2 * std::numbers::pi * static_cast<double>( i ) / static_cast<double>( corners );
            circle.push_back(
                geometry::add( center, geometry::add( geometry::scale( u, radius * std::cos( angle ) ),
                                                      geometry::scale( v, radius * std::sin( angle ) ) ) ) );
        }
        return prism_volume( circle, depth );
    }
} // namespace tetramesh
