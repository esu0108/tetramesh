// Boxes that overlap, as one mesh with a region per material. The last one counts where they
// overlap, and one of them is a hole.
#include <tetramesh/combine.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <optional>
#include <vector>

tetramesh::surface_mesh box( const std::array<double, 3>& lo, const std::array<double, 3>& hi )
{
    tetramesh::surface_mesh s;
    for ( const double z : { lo[ 2 ], hi[ 2 ] } )
        s.coordinates.insert( s.coordinates.end(), { lo[ 0 ], lo[ 1 ], z, hi[ 0 ], lo[ 1 ], z, hi[ 0 ], hi[ 1 ], z,
                                                     lo[ 0 ], hi[ 1 ], z } );
    s.triangles = { 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                    1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };
    return s;
}

int main()
{
    const tetramesh::surface_mesh block = box( { 0, 0, 0 }, { 4, 4, 4 } );
    const tetramesh::surface_mesh bar = box( { -1, 1.5, 1.5 }, { 5, 2.5, 2.5 } );
    const tetramesh::surface_mesh core = box( { 1, 1, 1 }, { 2, 3, 3 } );
    const tetramesh::surface_mesh hole = box( { 3, 1, 3 }, { 3.5, 3, 5 } );

    // The core counts more than the bar, and the bar more than the block.
    const std::vector<tetramesh::body> bodies{
        { block.view(), 1 }, { bar.view(), 2 }, { core.view(), 3 }, { hole.view(), std::nullopt } };
    const auto combined = tetramesh::combine_bodies( bodies );
    if ( !combined || !combined->remaining.is_valid() )
    {
        std::cerr << ( combined ? tetramesh::to_error( combined->remaining ) : combined.error() ).message << '\n';
        return 1;
    }

    tetramesh::generate_options options;
    options.plc = true;
    options.region_seeds = combined->region_seeds;
    options.refinement.enabled = true;
    options.refinement.size.regions = { { 1, 0.6 }, { 2, 0.3 }, { 3, 0.3 } };
    options.optimization.enabled = true;
    const auto result = tetramesh::generate( combined->surface.view(), options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    std::map<std::int32_t, std::size_t> counts;
    for ( const std::int32_t region : result->mesh.tetrahedron_regions ) ++counts[ region ];
    for ( const auto& [ region, count ] : counts )
        std::cout << "region " << region << ": " << count << " tetrahedra\n";
    return tetramesh::io::write_msh( result->mesh, "combine.msh" ) ? 0 : 1;
}
