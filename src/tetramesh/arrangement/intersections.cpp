#include "tetramesh/arrangement/intersections.hpp"

#include "tetramesh/arrangement/common_parts.hpp"
#include "tetramesh/arrangement/split_triangle.hpp"
#include "tetramesh/arrangement/vertex_pool.hpp"
#include "tetramesh/spatial/overlapping_pairs.hpp"
#include "tetramesh/surface/triangle_conflict.hpp"

#include <utility>

namespace tetramesh::arrangement
{
    using geometry::bounding_box;
    using spatial::index_pair;

    std::size_t split_pairs( working_surface& s, const std::vector<index_pair>& pairs, double distance,
                             std::vector<char>* marked )
    {
        vertex_pool pool( s.points, s.used_vertices(), distance );
        common_parts common( s, pool );
        for ( const auto& [ t, other ] : pairs ) common.add( t, other );
        return split_triangles( s, pool, common.segments(), marked );
    }

    std::vector<index_pair> find_intersections( const working_surface& s, unsigned threads )
    {
        std::vector<bounding_box> boxes( s.triangles.size() );
        for ( std::size_t t = 0; t < boxes.size(); ++t ) boxes[ t ] = s.box_of( s.triangles[ t ] );
        return spatial::overlapping_pairs( boxes, threads,
                                           [ & ]( index_t t, index_t other )
                                           {
                                               return surface::triangles_conflict( s.triangles[ t ],
                                                                                   s.triangles[ other ], s.points );
                                           } );
    }

    std::size_t split_intersections( working_surface& s, std::vector<index_pair> pairs, double distance,
                                     std::vector<char>& marked, unsigned threads )
    {
        constexpr int max_rounds = 8;
        for ( int round = 0; round < max_rounds && !pairs.empty(); ++round )
        {
            split_pairs( s, pairs, distance, &marked );
            pairs = find_intersections( s, threads );
        }
        return pairs.size();
    }
} // namespace tetramesh::arrangement
