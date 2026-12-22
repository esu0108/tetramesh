// A tank with round electrodes on its wall: marks them on the surface and refines the mesh
// near them.
#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/sizing.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <numbers>
#include <vector>

namespace
{
    // A closed cylinder of radius 1 and height 1.
    tetramesh::surface_mesh make_tank( tetramesh::index_t segments )
    {
        tetramesh::surface_mesh m;
        m.coordinates = { 0, 0, 0, 0, 0, 1 };
        for ( tetramesh::index_t i = 0; i < segments; ++i )
        {
            const double angle = 2 * std::numbers::pi * i / segments;
            const double x = std::cos( angle ), y = std::sin( angle );
            m.coordinates.insert( m.coordinates.end(), { x, y, 0, x, y, 1 } );
            const tetramesh::index_t a = 2 + 2 * i, b = 2 + 2 * ( ( i + 1 ) % segments );
            m.triangles.insert( m.triangles.end(), { a, b, b + 1, a, b + 1, a + 1, 0, b, a, 1, a + 1, b + 1 } );
        }
        return m;
    }
} // namespace

int main()
{
    const tetramesh::surface_mesh tank = make_tank( 48 );

    // Electrode i gets the surface id i + 1. The rest of the surface keeps 0.
    constexpr int electrodes = 8;
    std::vector<tetramesh::imprint_area> areas;
    for ( int i = 0; i < electrodes; ++i )
    {
        const double angle = 2 * std::numbers::pi * i / electrodes;
        const double x = std::cos( angle ), y = std::sin( angle );
        const auto electrode = tetramesh::cylinder_volume( { x, y, 0.5 }, { x, y, 0 }, 0.1, 0.2 );
        if ( !electrode ) return 1;
        areas.push_back( { { *electrode }, i + 1 } );
    }
    // 1/4 of the length of the edges around an electrode.
    const double tolerance = 0.25 * 2 * std::numbers::pi * 0.1 / 32;
    const auto marked = tetramesh::imprint( tank.view(), areas, { tolerance } );
    if ( !marked )
    {
        std::cerr << marked.error().message << '\n';
        return 1;
    }

    tetramesh::generate_options options;
    options.merge_coplanar_facets = true; // the splits inside flat faces do not matter
    options.refinement.enabled = true;
    options.refinement.size.global_size = 0.2;
    options.refinement.size.gradation = 0.5;
    options.optimization.enabled = true;
    for ( int i = 0; i < electrodes; ++i )
    {
        const auto patch = tetramesh::surface_patch( marked->surface.view(), i + 1, 0.04 );
        if ( !patch ) return 1;
        options.refinement.size.patches.push_back( *patch );
    }
    const auto result = tetramesh::generate( marked->surface.view(), options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    std::vector<std::size_t> triangles( electrodes + 1 );
    for ( const std::int32_t id : result->mesh.boundary_triangle_surface_ids )
        ++triangles[ static_cast<std::size_t>( id ) ];
    std::cout << result->statistics.tetrahedra << " tetrahedra; boundary triangles per electrode:";
    for ( std::size_t i = 1; i < triangles.size(); ++i ) std::cout << ' ' << triangles[ i ];
    std::cout << '\n';
    return tetramesh::io::write_msh( result->mesh, "tank.msh" ) ? 0 : 1;
}
