// Two boxes that share a face, as two regions with different sizes.
#include <tetramesh/generate.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <vector>

int main()
{
    // x = 0, 1 and 2; the face at x = 1 belongs to both boxes and is given once.
    std::vector<double> coordinates;
    for ( const double x : { 0.0, 1.0, 2.0 } )
        coordinates.insert( coordinates.end(), { x, 0, 0, x, 1, 0, x, 1, 1, x, 0, 1 } );

    std::vector<tetramesh::index_t> triangles;
    std::vector<std::int32_t> surface_ids;
    const auto add_quad = [ & ]( const std::array<tetramesh::index_t, 4>& q, std::int32_t id )
    {
        triangles.insert( triangles.end(), { q[ 0 ], q[ 1 ], q[ 2 ], q[ 0 ], q[ 2 ], q[ 3 ] } );
        surface_ids.insert( surface_ids.end(), 2, id );
    };
    add_quad( { 0, 3, 2, 1 }, 1 );   // x = 0
    add_quad( { 4, 5, 6, 7 }, 2 );   // x = 1
    add_quad( { 8, 9, 10, 11 }, 3 ); // x = 2
    for ( const tetramesh::index_t k : { 0u, 4u } )
        for ( tetramesh::index_t i = 0; i < 4; ++i )
        {
            const tetramesh::index_t j = ( i + 1 ) % 4;
            add_quad( { k + i, k + j, k + j + 4, k + i + 4 }, 4 );
        }

    // plc: more than two triangles may meet at an edge, in any orientation.
    tetramesh::generate_options options;
    options.plc = true;
    const std::vector<tetramesh::region_seed> seeds{ { { 0.5, 0.5, 0.5 }, 10 }, { { 1.5, 0.5, 0.5 }, 20 } };
    options.region_seeds = seeds;
    options.refinement.enabled = true;
    options.refinement.size.regions = { { 10, 0.15 }, { 20, 0.4 } };
    options.optimization.enabled = true;

    const auto result = tetramesh::generate( { coordinates, triangles, surface_ids }, options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    const tetramesh::tet_mesh& mesh = result->mesh;
    std::size_t first = 0;
    for ( const std::int32_t region : mesh.tetrahedron_regions ) first += region == 10 ? 1 : 0;
    std::cout << "region 10: " << first << " tetrahedra, region 20: " << mesh.tetrahedron_regions.size() - first
              << '\n';

    // The boundary triangles carry the surface ids, for boundary conditions.
    std::size_t inlet = 0;
    for ( const std::int32_t id : mesh.boundary_triangle_surface_ids ) inlet += id == 1 ? 1 : 0;
    std::cout << "triangles on x = 0: " << inlet << '\n';
    return 0;
}
