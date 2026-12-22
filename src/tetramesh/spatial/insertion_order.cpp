#include "tetramesh/spatial/insertion_order.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/support/splitmix64.hpp"

#include <algorithm>
#include <cmath>

namespace tetramesh::spatial
{
    namespace
    {
        std::uint64_t spread_bits_21( std::uint64_t v ) noexcept
        {
            v &= 0x1FFFFFull;
            v = ( v | ( v << 32 ) ) & 0x1F00000000FFFFull;
            v = ( v | ( v << 16 ) ) & 0x1F0000FF0000FFull;
            v = ( v | ( v << 8 ) ) & 0x100F00F00F00F00Full;
            v = ( v | ( v << 4 ) ) & 0x10C30C30C30C30C3ull;
            v = ( v | ( v << 2 ) ) & 0x1249249249249249ull;
            return v;
        }

        std::uint64_t quantize( double v, double lo, double hi ) noexcept
        {
            if ( !( hi > lo ) ) return 0;
            const double t = ( v - lo ) / ( hi - lo );
            const double q = std::floor( std::clamp( t, 0.0, 1.0 ) * 2097151.0 );
            return static_cast<std::uint64_t>( q );
        }
    } // namespace

    std::uint64_t morton_code( const geometry::point3d& p, const geometry::bounding_box& box ) noexcept
    {
        std::uint64_t code = 0;
        for ( std::size_t k = 0; k < 3; ++k )
            code |= spread_bits_21( quantize( p[ k ], box.lo[ k ], box.hi[ k ] ) ) << k;
        return code;
    }

    std::vector<index_t> brio_order( std::span<const geometry::point3d> points, std::uint64_t seed, unsigned threads )
    {
        const std::size_t n = points.size();
        std::vector<index_t> order;
        if ( n == 0 ) return order;
        constexpr std::size_t grain = 1u << 14;

        const auto boxes = support::map_chunks<geometry::bounding_box>( n, grain, threads,
                                                                        [ & ]( std::size_t b, std::size_t e )
                                                                        {
                                                                            geometry::bounding_box r;
                                                                            for ( std::size_t i = b; i < e; ++i )
                                                                                r.include( points[ i ] );
                                                                            return r;
                                                                        } );
        geometry::bounding_box bounds;
        for ( const geometry::bounding_box& part : boxes ) bounds.include( part );

        // The round is the number of trailing heads of a random coin sequence. The i-th
        // number of splitmix64 depends only on i, so this runs in parallel.
        struct key
        {
            int round;
            std::uint64_t morton;
            index_t index;
        };
        std::vector<key> keys( n );
        support::parallel_for( n, grain, threads,
                               [ & ]( std::size_t b, std::size_t e )
                               {
                                   for ( std::size_t i = b; i < e; ++i )
                                   {
                                       support::splitmix64 rng( seed + static_cast<std::uint64_t>( i ) *
                                                                           0x9E3779B97F4A7C15ull );
                                       int r = 0;
                                       std::uint64_t bits = rng.next();
                                       while ( ( bits & 1u ) == 0u && r < 62 )
                                       {
                                           ++r;
                                           bits >>= 1;
                                       }
                                       keys[ i ] = { r, morton_code( points[ i ], bounds ), static_cast<index_t>( i ) };
                                   }
                               } );
        // A large r is rare: those are the small, early rounds. Ties by index.
        support::parallel_sort(
            keys,
            []( const key& a, const key& b )
            {
                if ( a.round != b.round ) return a.round > b.round;
                if ( a.morton != b.morton ) return a.morton < b.morton;
                return a.index < b.index;
            },
            threads );
        order.resize( n );
        support::parallel_for( n, grain, threads,
                               [ & ]( std::size_t b, std::size_t e )
                               {
                                   for ( std::size_t i = b; i < e; ++i ) order[ i ] = keys[ i ].index;
                               } );
        return order;
    }
} // namespace tetramesh::spatial
