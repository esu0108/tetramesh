// Refinement and optimization: time, size and quality.
// Usage:
// tetramesh_bench_refine: a table for the built-in shapes
// tetramesh_bench_refine --dump-shapes DIR: writes the shapes as .off files
// tetramesh_bench_refine --mesh IN OUT.txt [h] [ratio] [min_dihedral] [merge] [threads]
// [regions] [opt_regions] [feature_size_factor]
// OUT.txt: "nodes N" and N lines "x y z", "tets M" and M lines "a b c d", "seconds S".

#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

using namespace tetramesh;

#if defined( _WIN32 )
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace
{
    double peak_memory_mb()
    {
#if defined( _WIN32 )
        PROCESS_MEMORY_COUNTERS pmc{};
        if ( !GetProcessMemoryInfo( GetCurrentProcess(), &pmc, sizeof( pmc ) ) ) return 0;
        return static_cast<double>( pmc.PeakWorkingSetSize ) / ( 1024.0 * 1024.0 );
#else
        rusage u{};
        getrusage( RUSAGE_SELF, &u );
#if defined( __APPLE__ )
        return static_cast<double>( u.ru_maxrss ) / ( 1024.0 * 1024.0 ); // bytes
#else
        return static_cast<double>( u.ru_maxrss ) / 1024.0; // kilobytes
#endif
#endif
    }

    // MSVC warns about std::fopen.
    std::FILE* open_for_write( const std::string& path )
    {
#ifdef _MSC_VER
        std::FILE* f = nullptr;
        if ( fopen_s( &f, path.c_str(), "w" ) != 0 ) f = nullptr;
#else
        std::FILE* f = std::fopen( path.c_str(), "w" );
#endif
        if ( f == nullptr ) std::fprintf( stderr, "cannot write %s\n", path.c_str() );
        return f;
    }

    struct shape
    {
        const char* name;
        test::mesh m;
    };

    std::vector<shape> shapes()
    {
        return { { "cube", test::box_mesh() },
                 { "hollow_box", test::hollow_box_mesh() },
                 { "sphere_20x40", test::uv_sphere_mesh( 20, 40 ) },
                 { "star_prism_5", test::star_prism_mesh() },
                 { "star_prism_200", test::star_prism_mesh( 200 ) },
                 { "slabs_8", test::stacked_slabs_mesh( 73, 8 ) } };
    }

    generate_options make_options( double h, double ratio, double min_dihedral, bool merge = true )
    {
        generate_options o;
        o.merge_coplanar_facets = merge;
        if ( h > 0 || ratio > 0 )
        {
            refinement_options& refinement = o.refinement.emplace();
            refinement.size.global_size = h;
            refinement.max_radius_edge_ratio = ratio;
        }
        if ( min_dihedral > 0 ) o.optimization.emplace().min_dihedral_deg = min_dihedral;
        return o;
    }

    void row( const char* name, const test::mesh& m, double h, double ratio, double min_dihedral )
    {
        const auto o = make_options( h, ratio, min_dihedral );
        const auto t0 = std::chrono::steady_clock::now();
        auto r = generate( m.view(), o );
        const double s = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
        if ( !r )
        {
            std::printf( "%-13s FAILED: %s\n", name, r.error().message.c_str() );
            return;
        }
        const auto q = analyze( r.value().mesh );
        const auto u = report_unmet( r.value().mesh, o, r.value().statistics.refinement );
        std::printf(
            "%-13s h=%-5g B=%-3g opt=%-3g tets=%8zu  min_dih=%7.3f  max_dih=%7.2f  max_re=%9.3g  unmet=%6zu  %7.3f s\n",
            name, h, ratio, min_dihedral, r.value().statistics.tetrahedra, q.min_dihedral_deg.min,
            q.max_dihedral_deg.max, q.radius_edge_ratio.max,
            u.tetrahedra.size() == 1000 ? std::size_t{ 1000 } : u.tetrahedra.size(), s );
    }

    int mesh_file( int argc, char** argv )
    {
        auto read = io::read_surface( argv[ 2 ] );
        if ( !read )
        {
            std::fprintf( stderr, "cannot read %s: %s\n", argv[ 2 ], read.error().message.c_str() );
            return 1;
        }
        const surface_mesh& m = read.value();
        const double h = argc > 4 ? std::atof( argv[ 4 ] ) : 0;
        const double ratio = argc > 5 ? std::atof( argv[ 5 ] ) : 0;
        const double min_dihedral = argc > 6 ? std::atof( argv[ 6 ] ) : 0;
        const auto t0 = std::chrono::steady_clock::now();
        auto opts = make_options( h, ratio, min_dihedral, argc > 7 ? std::atoi( argv[ 7 ] ) != 0 : true );
        if ( argc > 8 ) opts.threads = static_cast<unsigned>( std::atoi( argv[ 8 ] ) );
        const std::size_t regions = argc > 9 ? static_cast<std::size_t>( std::atoi( argv[ 9 ] ) ) : 0;
        if ( opts.refinement )
        {
            opts.refinement->regions = regions;
            if ( argc > 11 ) opts.refinement->feature_size_factor = std::atof( argv[ 11 ] );
        }
        if ( opts.optimization )
            opts.optimization->regions = argc > 10 ? static_cast<std::size_t>( std::atoi( argv[ 10 ] ) ) : regions;
        auto r = generate( m.view(), opts );
        const double s = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
        if ( !r )
        {
            std::fprintf( stderr, "generate failed (%s, stage %d): %s\n",
                          std::string( to_string( r.error().code ) ).c_str(), static_cast<int>( r.error().stage ),
                          r.error().message.c_str() );
            return 1;
        }
        const auto& out = r.value().mesh;
        const auto& st = r.value().statistics;
        std::FILE* f = open_for_write( argv[ 3 ] );
        if ( f == nullptr ) return 1;
        std::fprintf( f, "nodes %zu\n", out.coordinates.size() / 3 );
        for ( std::size_t i = 0; i < out.coordinates.size(); i += 3 )
            std::fprintf( f, "%.17g %.17g %.17g\n", out.coordinates[ i ], out.coordinates[ i + 1 ],
                          out.coordinates[ i + 2 ] );
        std::fprintf( f, "tets %zu\n", out.tetrahedra.size() / 4 );
        for ( std::size_t i = 0; i < out.tetrahedra.size(); i += 4 )
            std::fprintf( f, "%u %u %u %u\n", out.tetrahedra[ i ], out.tetrahedra[ i + 1 ], out.tetrahedra[ i + 2 ],
                          out.tetrahedra[ i + 3 ] );
        std::fprintf( f, "seconds %.6f\n", s );
        std::fclose( f );
        const auto& tm = st.timings;
        std::fprintf( stderr,
                      "refinement: flips %zu segment points %zu facet points %zu interior points %zu budget %zu%s\n",
                      st.refinement.flips, st.refinement.segment_points, st.refinement.facet_points,
                      st.refinement.interior_points, st.refinement.point_budget,
                      st.refinement.budget_exhausted ? " (exhausted)" : "" );
        std::fprintf( stderr, "parallel rounds %zu inserted %zu (boundary %zu) deferred %zu\n",
                      st.refinement.parallel_rounds, st.refinement.round_insertions,
                      st.refinement.round_boundary_points, st.refinement.round_deferred );
        std::fprintf( stderr, "optimization: passes %zu face %zu edge %zu smoothed %zu rounds %zu in rounds %zu\n",
                      st.optimization.passes, st.optimization.face_removals, st.optimization.edge_removals,
                      st.optimization.smoothed, st.optimization.parallel_rounds, st.optimization.round_changes );
        std::fprintf( stderr,
                      "stages [s]: input %.3f delaunay %.3f segments %.3f facets %.3f regions %.3f refine %.3f "
                      "optimize %.3f repair %.3f "
                      "output %.3f validate %.3f total %.3f\n",
                      tm.input_validation, tm.delaunay, tm.segment_recovery, tm.facet_recovery, tm.regions,
                      tm.refinement, tm.optimization, tm.rounding_repair, tm.output, tm.output_validation, tm.total );
        std::fprintf( stderr, "peak memory %.0f MB\n", peak_memory_mb() );
        return 0;
    }

    int dump_shapes( const char* dir )
    {
        std::error_code ec;
        std::filesystem::create_directories( dir, ec );
        for ( const auto& s : shapes() )
        {
            const std::string path = std::string( dir ) + "/" + s.name + ".off";
            std::FILE* f = open_for_write( path );
            if ( f == nullptr ) return 1;
            std::fprintf( f, "OFF\n%zu %zu 0\n", s.m.coords.size() / 3, s.m.tris.size() / 3 );
            for ( std::size_t i = 0; i < s.m.coords.size(); i += 3 )
                std::fprintf( f, "%.17g %.17g %.17g\n", s.m.coords[ i ], s.m.coords[ i + 1 ], s.m.coords[ i + 2 ] );
            for ( std::size_t i = 0; i < s.m.tris.size(); i += 3 )
                std::fprintf( f, "3 %u %u %u\n", s.m.tris[ i ], s.m.tris[ i + 1 ], s.m.tris[ i + 2 ] );
            std::fclose( f );
        }
        return 0;
    }
} // namespace

int main( int argc, char** argv )
{
    if ( argc >= 3 && std::string( argv[ 1 ] ) == "--dump-shapes" ) return dump_shapes( argv[ 2 ] );
    if ( argc >= 4 && std::string( argv[ 1 ] ) == "--mesh" ) return mesh_file( argc, argv );
    const auto list = shapes();
    for ( const auto& s : list )
    {
        row( s.name, s.m, 0, 0, 0 );
        row( s.name, s.m, 0, 2.0, 0 );
        row( s.name, s.m, 0, 2.0, 30 );
    }
    row( "cube", list[ 0 ].m, 0.2, 2.0, 30 );
    row( "cube", list[ 0 ].m, 0.1, 2.0, 30 );
    row( "cube", list[ 0 ].m, 0.05, 2.0, 30 );
    row( "sphere_20x40", list[ 2 ].m, 0.15, 2.0, 30 );
    row( "sphere_20x40", list[ 2 ].m, 0.075, 2.0, 30 );
    return 0;
}
