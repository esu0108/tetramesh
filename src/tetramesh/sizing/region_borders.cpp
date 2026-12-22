#include "tetramesh/sizing/region_borders.hpp"

#include "tetramesh/geometry/point.hpp"

#include <cstddef>

namespace tetramesh::sizing
{
    std::vector<region_border> region_borders( const tet_mesh& mesh )
    {
        std::vector<region_border> borders;
        if ( mesh.neighbors.size() != mesh.tetrahedra.size() ) return borders;
        for ( std::size_t k = 0; k < mesh.neighbors.size(); ++k )
        {
            const std::size_t t = k / 4, u = mesh.neighbors[ k ];
            if ( u == invalid_index || u < t || mesh.tetrahedron_regions[ t ] == mesh.tetrahedron_regions[ u ] )
                continue;
            const auto corner = [ & ]( std::size_t i )
            {
                return geometry::point_at( mesh.coordinates, mesh.tetrahedra[ 4 * t + ( k + i ) % 4 ] );
            };
            borders.push_back( { { corner( 1 ), corner( 2 ), corner( 3 ) },
                                 { mesh.tetrahedron_regions[ t ], mesh.tetrahedron_regions[ u ] } } );
        }
        return borders;
    }
} // namespace tetramesh::sizing
