#include "tetramesh/geometry/location.hpp"

#include "tetramesh/geometry/predicates.hpp"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

namespace tetramesh::geometry
{
    namespace
    {
        // b[ i ]: orientation with vertex i replaced by p; s: that of the simplex.
        template <std::size_t N>
        simplex_location classify( const std::array<sign, N>& b, sign s )
        {
            simplex_location loc;
            std::uint8_t support = 0;
            for ( std::size_t i = 0; i < N; ++i )
            {
                if ( b[ i ] == -s ) return loc;
                if ( b[ i ] == s ) support = static_cast<std::uint8_t>( support | ( 1u << i ) );
            }
            loc.inside = true;
            loc.support = support;
            return loc;
        }
    } // namespace

    simplex_location locate_in_triangle( const point2d& p, const point2d& a, const point2d& b, const point2d& c )
    {
        const sign s = orient2d( a, b, c );
        assert( s != sign::zero && "degenerate triangle" );
        return classify<3>( { orient2d( p, b, c ), orient2d( a, p, c ), orient2d( a, b, p ) }, s );
    }

    simplex_location locate_in_tetrahedron( const point3d& p, const point3d& a, const point3d& b, const point3d& c,
                                            const point3d& d )
    {
        const sign s = orient3d( a, b, c, d );
        assert( s != sign::zero && "degenerate tetrahedron" );
        return classify<4>(
            { orient3d( p, b, c, d ), orient3d( a, p, c, d ), orient3d( a, b, p, d ), orient3d( a, b, c, p ) }, s );
    }
} // namespace tetramesh::geometry
