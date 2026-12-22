// Predicates: ns per call for generic and degenerate input.
// Usage: tetramesh_bench_predicates [iterations]

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

using namespace tetramesh::geometry;
using tetramesh::index_t;

namespace
{
    template <class F>
    double time_ns_per_call( std::size_t calls, F&& f )
    {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        const auto t1 = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::nano>( t1 - t0 ).count() / static_cast<double>( calls );
    }

    volatile int g_sink = 0;
} // namespace

int main( int argc, char** argv )
{
    const std::size_t n = argc > 1 ? static_cast<std::size_t>( std::atoll( argv[ 1 ] ) ) : 200000;

    std::mt19937_64 rng( 1 );
    std::uniform_real_distribution<double> u( -1.0, 1.0 );
    std::vector<point3d> rnd( n + 4 );
    for ( auto& p : rnd ) p = { u( rng ), u( rng ), u( rng ) };

    // Cospherical integer points (radius 5).
    std::vector<point3d> sph;
    for ( int x = -5; x <= 5; ++x )
        for ( int y = -5; y <= 5; ++y )
            for ( int z = -5; z <= 5; ++z )
                if ( x * x + y * y + z * z == 25 ) sph.push_back( { double( x ), double( y ), double( z ) } );
    std::uniform_int_distribution<std::size_t> pick( 0, sph.size() - 1 );
    const std::size_t nd = n / 20; // the exact path is much slower
    std::vector<std::size_t> idx( 5 * nd );
    for ( auto& i : idx ) i = pick( rng );

    int acc = 0;
    const double o3_fast =
        time_ns_per_call( n,
                          [ & ]
                          {
                              for ( std::size_t i = 0; i < n; ++i )
                                  acc += to_int( orient3d( rnd[ i ], rnd[ i + 1 ], rnd[ i + 2 ], rnd[ i + 3 ] ) );
                          } );
    const double is_fast = time_ns_per_call(
        n,
        [ & ]
        {
            for ( std::size_t i = 0; i < n; ++i )
                acc += to_int( insphere( rnd[ i ], rnd[ i + 1 ], rnd[ i + 2 ], rnd[ i + 3 ], rnd[ i + 4 ] ) );
        } );
    const double o3_exact =
        time_ns_per_call( nd,
                          [ & ]
                          {
                              for ( std::size_t i = 0; i < nd; ++i )
                                  acc += to_int( orient3d_exact( rnd[ i ], rnd[ i + 1 ], rnd[ i + 2 ], rnd[ i + 3 ] ) );
                          } );
    const double is_exact = time_ns_per_call(
        nd,
        [ & ]
        {
            for ( std::size_t i = 0; i < nd; ++i )
                acc += to_int( insphere_exact( rnd[ i ], rnd[ i + 1 ], rnd[ i + 2 ], rnd[ i + 3 ], rnd[ i + 4 ] ) );
        } );
    const double is_degenerate = time_ns_per_call(
        nd,
        [ & ]
        {
            for ( std::size_t i = 0; i < nd; ++i )
            {
                const std::size_t* k = &idx[ 5 * i ];
                acc += to_int( insphere( sph[ k[ 0 ] ], sph[ k[ 1 ] ], sph[ k[ 2 ] ], sph[ k[ 3 ] ], sph[ k[ 4 ] ] ) );
            }
        } );
    point_store store( std::span<const point3d>( rnd.data(), 1000 ) );
    std::vector<index_t> lnc_ids;
    for ( index_t i = 0; i + 1 < 1000; i += 2 ) lnc_ids.push_back( store.add_implicit( i, i + 1, 0.375 ) );
    const std::size_t nl = lnc_ids.size() - 4;
    const double o3_lnc =
        time_ns_per_call( nl,
                          [ & ]
                          {
                              for ( std::size_t i = 0; i < nl; ++i )
                                  acc += to_int( orient3d( store, lnc_ids[ i ], static_cast<index_t>( i ),
                                                           lnc_ids[ i + 2 ], static_cast<index_t>( i + 3 ) ) );
                          } );
    const double is_lnc = time_ns_per_call(
        nl,
        [ & ]
        {
            for ( std::size_t i = 0; i < nl; ++i )
                acc += to_int( insphere( store, lnc_ids[ i ], static_cast<index_t>( i ), lnc_ids[ i + 2 ],
                                         static_cast<index_t>( i + 3 ), lnc_ids[ i + 4 ] ) );
        } );
    g_sink = acc;

    std::printf( "calls(generic)=%zu calls(exact/degenerate)=%zu\n", n, nd );
    std::printf( "orient3d  filtered, generic input : %8.1f ns/call\n", o3_fast );
    std::printf( "insphere  filtered, generic input : %8.1f ns/call\n", is_fast );
    std::printf( "orient3d  exact-only              : %8.1f ns/call\n", o3_exact );
    std::printf( "insphere  exact-only              : %8.1f ns/call\n", is_exact );
    std::printf( "insphere  filtered, cospherical   : %8.1f ns/call\n", is_degenerate );
    std::printf( "orient3d  2 of 4 implicit (filter+exact) : %8.1f ns/call\n", o3_lnc );
    std::printf( "insphere  3 of 5 implicit (filter+exact) : %8.1f ns/call\n", is_lnc );
    return 0;
}
