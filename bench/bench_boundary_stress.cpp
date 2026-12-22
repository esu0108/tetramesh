// Boundary recovery on many generated inputs; counts the failures by reason.
// Usage: tetramesh_bench_boundary_stress KIND FIRST_SEED END_SEED
// KIND 0: stacked slabs, 1: slightly rotated boxes with small gaps, 2: thin noisy shells.
// Invalid inputs are skipped.

#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/validation.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>

using namespace tetramesh;

namespace
{
    struct rng01
    {
        std::mt19937_64 engine;
        double operator()() { return static_cast<double>( engine() >> 11 ) * 0x1p-53; }
    };

    void rotate( test::mesh& m, double ax, double ay, double az, std::size_t from = 0 )
    {
        for ( std::size_t p = from; p < m.coords.size(); p += 3 )
        {
            const double x = m.coords[ p ], y = m.coords[ p + 1 ], z = m.coords[ p + 2 ];
            const double y1 = y * std::cos( ax ) - z * std::sin( ax ), z1 = y * std::sin( ax ) + z * std::cos( ax );
            const double x2 = x * std::cos( ay ) + z1 * std::sin( ay ), z2 = -x * std::sin( ay ) + z1 * std::cos( ay );
            m.coords[ p ] = x2 * std::cos( az ) - y1 * std::sin( az );
            m.coords[ p + 1 ] = x2 * std::sin( az ) + y1 * std::cos( az );
            m.coords[ p + 2 ] = z2;
        }
    }

    test::mesh rotated_boxes( unsigned seed, int n )
    {
        rng01 u{ std::mt19937_64( seed ) };
        test::mesh m;
        for ( int i = 0; i < n; ++i )
            for ( int j = 0; j < n; ++j )
                for ( int k = 0; k < 2; ++k )
                {
                    // The rotation stays below the gap.
                    const double g = std::pow( 10.0, -1.0 - 2.5 * u() );
                    test::mesh b = test::box_mesh( -0.5 + g, -0.5 + g, -0.5 + g, 1 - 2 * g, 1 - 2 * g, 1 - 2 * g );
                    rotate( b, ( u() - 0.5 ) * g, ( u() - 0.5 ) * g, ( u() - 0.5 ) * g );
                    for ( std::size_t p = 0; p < b.coords.size(); p += 3 )
                    {
                        b.coords[ p ] += i;
                        b.coords[ p + 1 ] += j;
                        b.coords[ p + 2 ] += k;
                    }
                    m.append( b );
                }
        return m;
    }

    test::mesh thin_shell( unsigned seed )
    {
        rng01 u{ std::mt19937_64( seed ) };
        const double gap = std::pow( 10.0, -1.0 - 2.0 * u() );
        const int r1 = 6 + static_cast<int>( u() * 14 ), r2 = 6 + static_cast<int>( u() * 14 );
        test::mesh outer = test::uv_sphere_mesh( r1, 2 * r1 + static_cast<int>( u() * 5 ), 1.0 );
        test::mesh inner = test::uv_sphere_mesh( r2, 2 * r2 + static_cast<int>( u() * 5 ), 1.0 - gap );
        rotate( inner, u() * 3, u() * 3, 0.0 );
        for ( test::mesh* m : { &outer, &inner } )
        {
            for ( std::size_t p = 0; p < m->coords.size(); p += 3 )
            {
                const double f = 1.0 + ( u() - 0.5 ) * gap * 0.4;
                for ( int a = 0; a < 3; ++a ) m->coords[ p + static_cast<std::size_t>( a ) ] *= f;
            }
        }
        outer.append( inner, true );
        return outer;
    }
} // namespace

int main( int argc, char** argv )
{
    if ( argc < 4 )
    {
        std::fprintf( stderr, "usage: %s KIND FIRST_SEED END_SEED\n", argv[ 0 ] );
        return 2;
    }
    const int kind = std::atoi( argv[ 1 ] );
    const unsigned first = static_cast<unsigned>( std::atoi( argv[ 2 ] ) );
    const unsigned end = static_cast<unsigned>( std::atoi( argv[ 3 ] ) );
    std::map<std::string, int> failures;
    int ok = 0, invalid = 0;
    std::size_t missing = 0, expansions = 0;
    for ( unsigned s = first; s < end; ++s )
    {
        const test::mesh m = kind == 0   ? test::stacked_slabs_mesh( s, 3 + static_cast<int>( s % 28 ) )
                             : kind == 1 ? rotated_boxes( s, 2 + static_cast<int>( s % 4 ) )
                                         : thin_shell( s );
        const auto report = validate_surface( m.view() );
        if ( !report || !report.value().is_valid() )
        {
            ++invalid;
            continue;
        }
        const auto r = generate( m.view(), generate_options{} );
        if ( r )
        {
            ++ok;
            missing += r.value().statistics.recovery.missing_facets;
            expansions += r.value().statistics.recovery.cavity_expansions;
            continue;
        }
        const std::string& msg = r.error().message;
        const auto open = msg.find( '(' );
        const auto close = open == std::string::npos ? open : msg.find( ')', open );
        const std::string reason =
            open == std::string::npos ? msg.substr( 0, 80 ) : msg.substr( open, close - open + 1 );
        const std::string key = "stage " + std::to_string( static_cast<int>( r.error().stage ) ) + " " + reason;
        if ( failures[ key ]++ == 0 ) std::printf( "seed %u: %s\n", s, msg.substr( 0, 200 ).c_str() );
    }
    std::printf( "ok %d  invalid input %d  missing facets %zu  cavity expansions %zu\n", ok, invalid, missing,
                 expansions );
    for ( const auto& [ key, count ] : failures ) std::printf( "%6d  %s\n", count, key.c_str() );
    return failures.empty() ? 0 : 1;
}
