// Meshes a surface from a file: mesh_file INPUT(.obj .stl .ply .off) OUTPUT(.msh .vtu) [SIZE]
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/validation.hpp>

#include <cstdlib>
#include <filesystem>
#include <iostream>

int main( int argc, char** argv )
{
    if ( argc < 3 )
    {
        std::cerr << "usage: mesh_file INPUT OUTPUT [SIZE]\n";
        return 2;
    }

    const auto surface = tetramesh::io::read_surface( argv[ 1 ] );
    if ( !surface )
    {
        std::cerr << surface.error().message << '\n';
        return 1;
    }

    // generate() checks the input as well; the report lists every problem.
    const auto report = tetramesh::validate_surface( surface->view() );
    if ( !report )
    {
        std::cerr << report.error().message << '\n';
        return 1;
    }
    for ( const auto& issue : report->issues )
        std::cerr << to_string( issue.kind ) << ": " << issue.elements[ 0 ] << '\n';
    if ( !report->is_valid() ) return 1;

    tetramesh::generate_options options;
    options.merge_coplanar_facets = true;
    options.refinement.enabled = true;
    options.refinement.size.global_size = argc > 3 ? std::atof( argv[ 3 ] ) : 0;
    options.optimization.enabled = true;
    const auto result = tetramesh::generate( surface->view(), options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    const auto quality = tetramesh::analyze( result->mesh );
    const auto unmet = tetramesh::report_unmet( result->mesh, options, result->statistics.refinement );
    std::cout << quality.tetrahedra << " tetrahedra, smallest dihedral angle " << quality.min_dihedral_deg.min
              << " degrees, " << unmet.radius_edge_violations << " above the radius-edge bound, "
              << unmet.size_violations << " above the size\n";

    const std::filesystem::path output = argv[ 2 ];
    const auto written = output.extension() == ".vtu" ? tetramesh::io::write_vtu( result->mesh, output )
                                                      : tetramesh::io::write_msh( result->mesh, output );
    if ( !written )
    {
        std::cerr << written.error().message << '\n';
        return 1;
    }
    return 0;
}
