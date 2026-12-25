#include "tetramesh/combine/split_bodies.hpp"

#include "tetramesh/arrangement/connect.hpp"
#include "tetramesh/arrangement/intersections.hpp"
#include "tetramesh/arrangement/vertex_pool.hpp"
#include "tetramesh/spatial/overlapping_pairs.hpp"

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <vector>

namespace tetramesh::combine
{
    using geometry::point3d;
    using spatial::index_pair;

    namespace
    {
        // Triangles of different bodies whose boxes are within the distance.
        std::vector<index_pair> near_pairs( const working_surface& s, double distance, unsigned threads )
        {
            std::vector<geometry::bounding_box> boxes;
            for ( const triple& t : s.triangles ) boxes.push_back( s.box_of( t ).widened( distance ) );
            return spatial::overlapping_pairs( boxes, threads,
                                               [ & ]( index_t t, index_t other )
                                               {
                                                   return s.bodies[ t ] != s.bodies[ other ];
                                               } );
        }

        // Vertices within the distance become one.
        void merge_near_vertices( working_surface& s, double distance )
        {
            std::vector<point3d> kept;
            vertex_pool pool( kept, {}, distance );
            std::vector<index_t> first; // vertex per kept point
            std::vector<index_t> new_id( s.points.size() );
            std::iota( new_id.begin(), new_id.end(), index_t{ 0 } );
            for ( const index_t v : s.used_vertices() )
            {
                const index_t k = pool.add( s.points[ v ] );
                if ( k == first.size() ) first.push_back( v );
                new_id[ v ] = first[ k ];
            }
            s.rename_vertices( new_id );
        }
    } // namespace

    double split_bodies( working_surface& s, double gap, unsigned threads )
    {
        const double size = s.extent(), distance = std::max( gap, point_rounding * size );
        std::vector<index_pair> pairs = near_pairs( s, distance, threads );
        if ( pairs.empty() ) return 0;
        align_coordinates( s, coordinate_rounding * size );
        merge_near_vertices( s, distance );
        // The rounding of new points can make the parts meet again.
        constexpr int max_rounds = 8;
        for ( int round = 0; round < max_rounds && split_pairs( s, pairs, distance ) > 0; ++round )
        {
            pairs = near_pairs( s, distance, threads );
            const auto meeting = find_intersections( s, threads );
            pairs.insert( pairs.end(), meeting.begin(), meeting.end() );
        }
        return distance;
    }
} // namespace tetramesh::combine
