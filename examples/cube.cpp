// Meshes a cube and writes it for ParaView.
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>

#include <iostream>
#include <vector>

int main()
{
    // The triangles must have the same orientation; here, counterclockwise from outside.
    const std::vector<double> coordinates{ 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    const std::vector<tetramesh::index_t> triangles{ 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                                     1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };

    tetramesh::generate_options options;
    options.refinement.enabled = true;
    options.refinement.size.global_size = 0.2;
    options.optimization.enabled = true;

    const auto result = tetramesh::generate( { coordinates, triangles }, options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    const tetramesh::tet_mesh& mesh = result->mesh;
    std::cout << mesh.coordinates.size() / 3 << " vertices, " << mesh.tetrahedra.size() / 4 << " tetrahedra\n";

    const auto written = tetramesh::io::write_vtu( mesh, "cube.vtu" );
    if ( !written )
    {
        std::cerr << written.error().message << '\n';
        return 1;
    }
    return 0;
}
