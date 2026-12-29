// Delaunay construction of random points and of a lattice.
// Usage: tetramesh_bench_delaunay [max_points]

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

using tetramesh::delaunay::point3d;
using tetramesh::delaunay::triangulation;

namespace
{
    void run( const char* name, const std::vector<point3d>& pts )
    {
        const auto t0 = std::chrono::steady_clock::now();
        tetramesh::delaunay::delaunay_statistics s;
        auto r = triangulation::build( pts, {}, &s );
        const auto t1 = std::chrono::steady_clock::now();
        if ( !r.has_value() )
        {
            std::printf( "%-8s n=%9zu  FAILED: %s\n", name, pts.size(), r.error().message.c_str() );
            return;
        }
        const auto& tr = r.value();
        const double ms = std::chrono::duration<double, std::milli>( t1 - t0 ).count();
        const auto check = tetramesh::delaunay::check_triangulation( tr );
        std::printf( "%-8s n=%9zu  %9.1f ms  %6.2f Mpts/s  tets=%9zu  walk/pt=%5.2f  cavity/pt=%5.2f  valid=%d\n", name,
                     pts.size(), ms, static_cast<double>( pts.size() ) / ms / 1000.0, check.finite_tetrahedra,
                     double( s.walk_steps ) / double( s.inserted_points ),
                     double( s.cavity_tetrahedra ) / double( s.inserted_points ), check.ok ? 1 : 0 );
    }
} // namespace

int main( int argc, char** argv )
{
    const std::size_t max_n = argc > 1 ? std::strtoull( argv[ 1 ], nullptr, 10 ) : 1000000;
    std::mt19937_64 rng( 1 );
    std::uniform_real_distribution<double> u( 0.0, 1.0 );
    for ( std::size_t n = 10000; n <= max_n; n *= 10 )
    {
        std::vector<point3d> p( n );
        for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
        run( "random", p );
        const int side = static_cast<int>( std::cbrt( double( n ) ) + 0.5 );
        std::vector<point3d> l;
        for ( int i = 0; i < side; ++i )
            for ( int j = 0; j < side; ++j )
                for ( int k = 0; k < side; ++k ) l.push_back( { double( i ), double( j ), double( k ) } );
        run( "lattice", l );
    }
    return 0;
}
