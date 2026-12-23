// Repairs a surface from a file and meshes it: repair INPUT(.obj .stl .ply .off) OUTPUT(.msh)
// [TOLERANCE [SIZE]]
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/repair.hpp>
#include <tetramesh/validation.hpp>

#include <cstdlib>
#include <iostream>

int main( int argc, char** argv )
{
    if ( argc < 3 )
    {
        std::cerr << "usage: repair INPUT OUTPUT [TOLERANCE [SIZE]]\n";
        return 2;
    }

    const auto surface = tetramesh::io::read_surface( argv[ 1 ] );
    if ( !surface )
    {
        std::cerr << surface.error().message << '\n';
        return 1;
    }

    tetramesh::repair_options repair;
    repair.tolerance = argc > 3 ? std::atof( argv[ 3 ] ) : 0;
    const auto repaired = tetramesh::repair_surface( surface->view(), repair );
    if ( !repaired )
    {
        std::cerr << repaired.error().message << '\n';
        return 1;
    }
    const tetramesh::repair_counts& counts = repaired->counts;
    std::cout << "merged vertices: " << counts.merged_vertices << '\n'
              << "removed triangles: " << counts.removed_triangles << '\n'
              << "flipped triangles: " << counts.flipped_triangles << '\n'
              << "filled holes: " << counts.filled_holes << '\n'
              << "resolved intersections: " << counts.resolved_intersections << '\n';

    // Not every problem can be repaired.
    if ( !repaired->remaining.is_valid() )
    {
        for ( const auto& issue : repaired->remaining.issues )
            std::cerr << to_string( issue.kind ) << ": " << issue.elements[ 0 ] << '\n';
        return 1;
    }

    tetramesh::generate_options options;
    options.merge_coplanar_facets = true; // the splits inside flat faces do not matter
    options.refinement.enabled = true;
    options.refinement.size.global_size = argc > 4 ? std::atof( argv[ 4 ] ) : 0;
    options.optimization.enabled = true;
    const auto result = tetramesh::generate( repaired->surface.view(), options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }
    std::cout << result->statistics.tetrahedra << " tetrahedra\n";

    const auto written = tetramesh::io::write_msh( result->mesh, argv[ 2 ] );
    if ( !written )
    {
        std::cerr << written.error().message << '\n';
        return 1;
    }
    return 0;
}
