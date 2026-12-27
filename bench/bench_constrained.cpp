// Segment recovery: number of added points and time.

#include "meshes.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"

#include <chrono>
#include <cstdio>
#include <vector>

using namespace tetramesh;

namespace
{
    void run( const char* name, const test::mesh& m )
    {
        std::vector<geometry::point3d> p;
        for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
            p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
        const auto t0 = std::chrono::steady_clock::now();
        auto tr = delaunay::triangulation::build( p ).value();
        const auto t1 = std::chrono::steady_clock::now();
        const auto segs = constrained::segments_of_triangles( m.tris );
        auto r = constrained::recover_segments( tr, segs );
        const auto t2 = std::chrono::steady_clock::now();
        const double dt_ms = std::chrono::duration<double, std::milli>( t1 - t0 ).count();
        const double rec_ms = std::chrono::duration<double, std::milli>( t2 - t1 ).count();
        if ( !r )
        {
            std::printf( "%-14s FAILED: %s\n", name, r.error().message.c_str() );
            return;
        }
        const auto& s = r.value().statistics;
        const auto t3 = std::chrono::steady_clock::now();
        auto f = constrained::recover_facets( tr, m.tris, {}, r.value() );
        const double fac_ms =
            std::chrono::duration<double, std::milli>( std::chrono::steady_clock::now() - t3 ).count();
        std::printf( "%-14s verts=%7zu segs=%7zu missing=%6zu steiner=%7zu  delaunay=%8.1f ms  segments=%8.1f ms", name,
                     p.size(), s.segments, s.initially_missing, s.steiner_points, dt_ms, rec_ms );
        if ( !f )
        {
            std::printf( "  facets FAILED: %s\n", f.error().message.c_str() );
            return;
        }
        const auto& fs = f.value().statistics;
        std::printf( "  facets=%6zu missing=%5zu steiner=%4zu  facet recovery=%8.1f ms\n", fs.facets,
                     fs.initially_missing, fs.steiner_points, fac_ms );
    }
} // namespace

int main()
{
    run( "sphere 40x80", test::uv_sphere_mesh( 40, 80 ) );
    run( "sphere 150x300", test::uv_sphere_mesh( 150, 300 ) );
    run( "star 5", test::star_prism_mesh( 5, 2.0, 0.7, 1.0 ) );
    run( "star 200", test::star_prism_mesh( 200, 2.0, 1.6, 1.0 ) );
    run( "tall star", test::star_prism_mesh( 5, 2.0, 0.3, 20.0 ) );
    run( "flat star", test::star_prism_mesh( 7, 3.0, 0.4, 0.05 ) );
    run( "hollow box", test::hollow_box_mesh() );
    run( "needle cone", test::needle_cone_mesh( 64, 0.05, 20.0 ) );
    run( "slabs 8 #73", test::stacked_slabs_mesh( 73, 8 ) );
    run( "slabs 40 #1", test::stacked_slabs_mesh( 1, 40 ) );
    run( "slabs 200 #2", test::stacked_slabs_mesh( 2, 200 ) );
    return 0;
}
