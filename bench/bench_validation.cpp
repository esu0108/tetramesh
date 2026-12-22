// Validation of UV spheres.
// Usage: tetramesh_bench_validation [max_rings]

#include <tetramesh/validation.hpp>

#include "meshes.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>

int main( int argc, char** argv )
{
    const int max_rings = argc > 1 ? std::atoi( argv[ 1 ] ) : 400;
    for ( int rings = 50; rings <= max_rings; rings *= 2 )
    {
        const auto mesh = tetramesh::test::uv_sphere_mesh( rings, 2 * rings );
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = tetramesh::validate_surface( mesh.view() );
        const auto t1 = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>( t1 - t0 ).count();
        std::printf( "triangles=%8zu  valid=%d  %9.1f ms  (%.2f us/triangle)\n", mesh.tris.size() / 3,
                     r.has_value() && r.value().is_valid() ? 1 : 0, ms, 1000.0 * ms / double( mesh.tris.size() / 3 ) );
    }
    return 0;
}
