#include "tetramesh/geometry/location.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/projection.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace tetramesh::geometry
{
    int simplex_location::dimension_of_face() const noexcept
    {
        if ( !inside ) return -1;
        return std::popcount( static_cast<unsigned>( support ) ) - 1;
    }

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

    simplex_location locate_in_triangle( const point3d& p, const point3d& a, const point3d& b, const point3d& c )
    {
        if ( orient3d( a, b, c, p ) != sign::zero ) return {};
        const int axis = projection_axis( a, b, c );
        assert( axis >= 0 && "degenerate triangle" );
        return locate_in_triangle( drop_axis( p, axis ), drop_axis( a, axis ), drop_axis( b, axis ),
                                   drop_axis( c, axis ) );
    }

    simplex_location locate_in_tetrahedron( const point3d& p, const point3d& a, const point3d& b, const point3d& c,
                                            const point3d& d )
    {
        const sign s = orient3d( a, b, c, d );
        assert( s != sign::zero && "degenerate tetrahedron" );
        return classify<4>(
            { orient3d( p, b, c, d ), orient3d( a, p, c, d ), orient3d( a, b, p, d ), orient3d( a, b, c, p ) }, s );
    }

    namespace
    {
        // <random> gives different numbers on different platforms.
        class probe_sequence
        {
        public:
            double next_unit() noexcept
            {
                m_state += 0x9E3779B97F4A7C15ull;
                std::uint64_t z = m_state;
                z = ( z ^ ( z >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
                z = ( z ^ ( z >> 27 ) ) * 0x94D049BB133111EBull;
                z ^= z >> 31;
                return static_cast<double>( z >> 11 ) * 0x1p-53;
            }

        private:
            std::uint64_t m_state = 0x7E55E7A0ull;
        };

        enum class probe_result
        {
            crossing,
            no_crossing,
            degenerate
        };

        // How the segment pq meets the triangle; p is not on it, and q is outside the
        // bounding box.
        probe_result probe_triangle( const point3d& p, const point3d& q, const point3d& a, const point3d& b,
                                     const point3d& c )
        {
            const sign sp = orient3d( a, b, c, p );
            const sign sq = orient3d( a, b, c, q );
            if ( sq == sign::zero )
            {
                // The segment lies in the plane, or meets it only at q.
                return sp == sign::zero ? probe_result::degenerate : probe_result::no_crossing;
            }
            if ( sp == sign::zero || sp == sq )
            {
                return probe_result::no_crossing;
            }
            const sign o1 = orient3d( p, q, a, b );
            const sign o2 = orient3d( p, q, b, c );
            const sign o3 = orient3d( p, q, c, a );
            const bool has_pos = o1 == sign::positive || o2 == sign::positive || o3 == sign::positive;
            const bool has_neg = o1 == sign::negative || o2 == sign::negative || o3 == sign::negative;
            if ( has_pos && has_neg ) return probe_result::no_crossing;
            if ( o1 == sign::zero || o2 == sign::zero || o3 == sign::zero ) return probe_result::degenerate;
            return probe_result::crossing;
        }
    } // namespace

    namespace
    {
        bounding_box bounds_of( std::span<const point3d> vertices )
        {
            bounding_box b;
            for ( const point3d& v : vertices ) b.include( v );
            return b;
        }

        bool decide_without_probe( const point3d& p, std::span<const point3d> vertices,
                                   std::span<const std::array<index_t, 3>> triangles, const bounding_box& b,
                                   polyhedron_location& out )
        {
            if ( !b.contains( p ) )
            {
                out = polyhedron_location::outside;
                return true;
            }
            for ( const auto& t : triangles )
            {
                if ( locate_in_triangle( p, vertices[ t[ 0 ] ], vertices[ t[ 1 ] ], vertices[ t[ 2 ] ] ).inside )
                {
                    out = polyhedron_location::on_boundary;
                    return true;
                }
            }
            return false;
        }

        // False if the segment meets an edge or a vertex.
        bool probe_parity( const point3d& p, const point3d& q, std::span<const point3d> vertices,
                           std::span<const std::array<index_t, 3>> triangles, polyhedron_location& out )
        {
            std::size_t crossings = 0;
            for ( const auto& t : triangles )
            {
                const probe_result r =
                    probe_triangle( p, q, vertices[ t[ 0 ] ], vertices[ t[ 1 ] ], vertices[ t[ 2 ] ] );
                if ( r == probe_result::degenerate ) return false;
                if ( r == probe_result::crossing ) ++crossings;
            }
            out = ( crossings % 2 == 1 ) ? polyhedron_location::inside : polyhedron_location::outside;
            return true;
        }
    } // namespace

    namespace detail
    {
        polyhedron_probe_result locate_in_polyhedron_with_probes( const point3d& p, std::span<const point3d> vertices,
                                                                  std::span<const std::array<index_t, 3>> triangles,
                                                                  std::span<const point3d> probes )
        {
            if ( triangles.empty() || vertices.empty() ) return { polyhedron_location::outside, 0 };
            const bounding_box b = bounds_of( vertices );
            polyhedron_location loc{};
            if ( decide_without_probe( p, vertices, triangles, b, loc ) ) return { loc, 0 };
            int used = 0;
            for ( const point3d& q : probes )
            {
                ++used;
                assert( !b.contains( q ) );
                if ( probe_parity( p, q, vertices, triangles, loc ) ) return { loc, used };
            }
            return { polyhedron_location::undetermined, used };
        }
    } // namespace detail

    polyhedron_location locate_in_polyhedron( const point3d& p, std::span<const point3d> vertices,
                                              std::span<const std::array<index_t, 3>> triangles )
    {
        if ( triangles.empty() || vertices.empty() ) return polyhedron_location::outside;
        const bounding_box b = bounds_of( vertices );
        polyhedron_location loc{};
        if ( decide_without_probe( p, vertices, triangles, b, loc ) ) return loc;

        const double ext = std::max( b.extent(), 1.0 );
        probe_sequence seq;
        constexpr std::size_t max_probes = 64;
        for ( std::size_t probe = 0; probe < max_probes; ++probe )
        {
            // Beyond the box along one axis, random in the others.
            const std::size_t axis = probe % 3;
            const bool positive = ( probe / 3 ) % 2 == 0;
            point3d q{};
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const double u = seq.next_unit();
                if ( k == axis )
                {
                    q[ k ] = positive ? b.hi[ k ] + ext * ( 1.0 + u ) : b.lo[ k ] - ext * ( 1.0 + u );
                }
                else
                {
                    q[ k ] = ( b.lo[ k ] - ext ) + ( b.hi[ k ] - b.lo[ k ] + 2.0 * ext ) * u;
                }
            }
            if ( !in_guaranteed_range( q ) ) continue;
            if ( probe_parity( p, q, vertices, triangles, loc ) ) return loc;
        }
        return polyhedron_location::undetermined;
    }
} // namespace tetramesh::geometry
