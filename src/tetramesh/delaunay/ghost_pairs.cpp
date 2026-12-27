#include "tetramesh/delaunay/ghost_pairs.hpp"

#include "tetramesh/delaunay/triangulation_detail.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>

namespace tetramesh::delaunay
{
    ghost_at_edge ghost_seen_from_edge( const std::array<index_t, 4>& vertices, std::size_t face, index_t id )
    {
        // The parity of ( a, b, infinite ): the infinite vertex is the largest.
        const bool opens = triangulation_detail::make_face_key( support::inward_face( vertices, face ) ).odd;
        return { vertices[ face ], opens, id };
    }

    bool pair_across_gaps( const geometry::point_store& store, index_t a, index_t b,
                           std::vector<ghost_at_edge>& ghosts )
    {
        if ( ghosts.size() == 2 ) return true;
        if ( ghosts.size() % 2 != 0 || ghosts.empty() ) return false;
        // 0: the direction of the first one, 1: the half turn after it, 2: opposite, 3: the other half.
        const index_t first = ghosts.front().w;
        const int axis = geometry::projection_axis( store, a, b, first );
        const auto part = [ & ]( index_t w )
        {
            const sign s = geometry::orient3d( store, a, b, first, w );
            if ( s != sign::zero ) return s == sign::positive ? 1 : 3;
            const bool same_side = geometry::orient2d_dropped( store, a, b, w, axis ) ==
                                   geometry::orient2d_dropped( store, a, b, first, axis );
            return same_side ? 0 : 2;
        };
        std::ranges::stable_sort( ghosts,
                                  [ & ]( const ghost_at_edge& x, const ghost_at_edge& y )
                                  {
                                      const int px = part( x.w ), py = part( y.w );
                                      if ( px != py ) return px < py;
                                      return geometry::orient3d( store, a, b, x.w, y.w ) == sign::positive;
                                  } );
        if ( !ghosts.front().opens ) std::ranges::rotate( ghosts, ghosts.begin() + 1 );
        for ( std::size_t k = 0; k < ghosts.size(); ++k )
            if ( ghosts[ k ].opens != ( k % 2 == 0 ) ) return false;
        return true;
    }
} // namespace tetramesh::delaunay
