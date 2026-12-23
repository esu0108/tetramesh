#include "tetramesh/refine/narrow_triangles.hpp"

#include <algorithm>
#include <cstddef>
#include <numbers>
#include <unordered_map>
#include <unordered_set>

namespace tetramesh::refine
{
    namespace
    {
        // A triangle is narrow if an angle is smaller than this, and if its width is below
        // this part of the size: a small size makes the pieces of the triangle less narrow.
        constexpr double narrow_angle = 40.0 * std::numbers::pi / 180.0;
        constexpr double narrow_width_ratio = 0.25;
        // Where the surface turns by more than this along a long edge, the triangle is as
        // narrow as the shape itself, for example at the side of a thin plate. Only small
        // tetrahedra are good there, so it is not protected.
        constexpr double sharp_turn = 50.0 * std::numbers::pi / 180.0;
        // The radius around the long edges, as a part of the width: reaches the middle of the
        // triangle.
        constexpr double radius_ratio = 0.5;

        // The edges where the surface makes a sharp turn, ends or branches.
        std::unordered_set<std::uint64_t> sharp_edges( const input_triangles& input )
        {
            struct sides
            {
                std::size_t count = 0;
                vec first; // from the edge into its first triangle
                bool turn = false;
            };
            std::unordered_map<std::uint64_t, sides> edges;
            input.for_each_corner(
                [ & ]( std::size_t, const input_triangles::corner& c )
                {
                    const vec inward = sub( c.ac, scale( c.ab, dot( c.ac, c.ab ) / dot( c.ab, c.ab ) ) );
                    sides& s = edges[ edge_key( c.a, c.b ) ];
                    if ( s.count++ == 0 )
                        s.first = inward;
                    else if ( std::numbers::pi - angle_between( s.first, inward ) > sharp_turn )
                        s.turn = true;
                } );
            std::unordered_set<std::uint64_t> sharp;
            for ( const auto& [ key, s ] : edges )
                if ( s.turn || s.count != 2 ) sharp.insert( key );
            return sharp;
        }

        double triangle_width( const input_triangles::corner& c )
        {
            const double longest = std::max( { length( c.ab ), length( c.ac ), length( sub( c.ac, c.ab ) ) } );
            return length( cross( c.ab, c.ac ) ) / longest;
        }

        bool is_narrow( double width, const input_triangles::corner& c, const working_mesh& mesh,
                        const sizing::size_evaluator* size )
        {
            if ( size == nullptr ) return true;
            const vec centroid = add( mesh.position( c.a ), scale( add( c.ab, c.ac ), 1.0 / 3 ) );
            const std::int32_t region = mesh.region[ mesh.tr.incident_tetrahedron( c.a ) ];
            return !( width > narrow_width_ratio * size->graded( centroid, region ) );
        }
    } // namespace

    std::map<std::uint64_t, double> narrow_triangle_radii( const input_triangles& input, const working_mesh& mesh,
                                                           const sizing::size_evaluator* size )
    {
        const std::unordered_set<std::uint64_t> sharp = sharp_edges( input );
        std::map<std::uint64_t, double> radii;
        input.for_each_corner(
            [ & ]( std::size_t, const input_triangles::corner& c )
            {
                if ( !( angle_between( c.ab, c.ac ) < narrow_angle ) ) return;
                // Inside of a larger facet there is more room.
                if ( input.is_inner( c.a, c.b ) || input.is_inner( c.a, c.c ) || input.is_inner( c.b, c.c ) ) return;
                const std::uint64_t long_edges[] = { edge_key( c.a, c.b ), edge_key( c.a, c.c ) };
                if ( sharp.count( long_edges[ 0 ] ) || sharp.count( long_edges[ 1 ] ) ) return;
                const double width = triangle_width( c );
                if ( !is_narrow( width, c, mesh, size ) ) return;
                for ( const std::uint64_t e : long_edges ) radii[ e ] = std::max( radii[ e ], radius_ratio * width );
            } );
        return radii;
    }
} // namespace tetramesh::refine
