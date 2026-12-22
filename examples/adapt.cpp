// Refines a mesh again and again where an error estimate is large, as an adaptive finite
// element solver does.
#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <utility>
#include <vector>

namespace
{
    // Stands in for the error estimate of a solver: wants small tetrahedra near the origin.
    std::vector<double> wanted_sizes( const tetramesh::tet_mesh& mesh, double finest )
    {
        std::vector<double> sizes;
        for ( std::size_t t = 0; t < mesh.tetrahedra.size(); t += 4 )
        {
            double center[ 3 ] = { 0, 0, 0 };
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t k = 0; k < 3; ++k )
                    center[ k ] += mesh.coordinates[ 3 * std::size_t{ mesh.tetrahedra[ t + i ] } + k ] / 4;
            sizes.push_back( finest + 0.4 * std::hypot( center[ 0 ], center[ 1 ], center[ 2 ] ) );
        }
        return sizes;
    }
} // namespace

int main()
{
    const std::vector<double> coordinates{ 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    const std::vector<tetramesh::index_t> triangles{ 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                                     1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };
    const tetramesh::surface_mesh_view surface{ coordinates, triangles };

    tetramesh::generate_options options;
    options.refinement.enabled = true;
    options.refinement.size.global_size = 0.5;
    auto generated = tetramesh::generate( surface, options );
    if ( !generated )
    {
        std::cerr << generated.error().message << '\n';
        return 1;
    }

    tetramesh::tet_mesh mesh = std::move( generated->mesh );
    std::cout << mesh.tetrahedra.size() / 4 << " tetrahedra\n";
    for ( const double finest : { 0.2, 0.1, 0.05 } )
    {
        const std::vector<double> sizes = wanted_sizes( mesh, finest );
        tetramesh::adapt_options adapt;
        adapt.element_sizes = sizes;
        auto refined = tetramesh::refine_mesh( mesh, surface, adapt );
        if ( !refined )
        {
            std::cerr << refined.error().message << '\n';
            return 1;
        }

        // Carry over the data of the elements.
        std::vector<double> data;
        for ( const tetramesh::index_t parent : refined->parent_tetrahedra ) data.push_back( sizes[ parent ] );

        mesh = std::move( refined->mesh );
        std::cout << mesh.tetrahedra.size() / 4 << " tetrahedra\n";
    }
    return 0;
}
