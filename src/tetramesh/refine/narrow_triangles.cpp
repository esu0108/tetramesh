#include "tetramesh/refine/narrow_triangles.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numbers>
#include <utility>
#include <vector>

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

        // From the edge ab into the triangle.
        vec inward( const input_triangles::corner& c )
        {
            return sub( c.ac, scale( c.ab, dot( c.ac, c.ab ) / dot( c.ab, c.ab ) ) );
        }

        // Per corner: along its edge ab, the surface makes a sharp turn, ends or branches.
        std::vector<char> sharp_edges( const input_triangles& input, unsigned threads )
        {
            const std::size_t corners = input.vertices().size();
            std::vector<std::pair<std::uint64_t, std::size_t>> edges( corners ); // with a corner
            support::parallel_for( corners, 4096, threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t k = begin; k < end; ++k )
                                       {
                                           const index_t b = input.vertices()[ input_triangles::next_corner( k ) ];
                                           edges[ k ] = { edge_key( input.vertices()[ k ], b ), k };
                                       }
                                   } );
            support::parallel_sort( edges, std::less<>(), threads );
            const auto same_edge = [ & ]( std::size_t i, std::size_t j )
            {
                return j < corners && edges[ i ].first == edges[ j ].first;
            };
            std::vector<char> sharp( corners, 1 );
            support::parallel_for(
                corners, 4096, threads,
                [ & ]( std::size_t begin, std::size_t end )
                {
                    for ( std::size_t i = begin; i < end; ++i )
                    {
                        // The first of exactly two.
                        if ( ( i > 0 && same_edge( i - 1, i ) ) || !same_edge( i, i + 1 ) || same_edge( i, i + 2 ) )
                            continue;
                        const std::size_t k = edges[ i ].second, l = edges[ i + 1 ].second;
                        const double turn = std::numbers::pi - angle_between( inward( input.corner_at( k ) ),
                                                                              inward( input.corner_at( l ) ) );
                        sharp[ k ] = sharp[ l ] = turn > sharp_turn ? 1 : 0;
                    }
                } );
            return sharp;
        }

        double triangle_width( const input_triangles::corner& c )
        {
            const double longest = std::max( { length( c.ab ), length( c.ac ), length( sub( c.ac, c.ab ) ) } );
            return length( cross( c.ab, c.ac ) ) / longest;
        }

        bool is_narrow( double width, const input_triangles::corner& c, const constrained_mesh& mesh,
                        const sizing::size_evaluator* size )
        {
            if ( size == nullptr ) return true;
            const vec centroid = add( mesh.position( c.a ), scale( add( c.ab, c.ac ), 1.0 / 3 ) );
            const std::int32_t region = mesh.region_of( mesh.tr().incident_tetrahedron( c.a ) );
            return !( width > narrow_width_ratio * size->graded( centroid, region ) );
        }

        // Whether the edges ab and ac of corner k are the long edges of a triangle to protect.
        bool has_long_edges( const input_triangles& input, const std::vector<char>& sharp, std::size_t k )
        {
            const input_triangles::corner c = input.corner_at( k );
            if ( !( angle_between( c.ab, c.ac ) < narrow_angle ) ) return false;
            // Inside of a larger facet there is more room.
            if ( input.is_inner( c.a, c.b ) || input.is_inner( c.a, c.c ) || input.is_inner( c.b, c.c ) ) return false;
            return sharp[ k ] == 0 && sharp[ input_triangles::previous_corner( k ) ] == 0;
        }
    } // namespace

    std::vector<edge_radius> narrow_triangle_radii( const input_triangles& input, const constrained_mesh& mesh,
                                                    const sizing::size_evaluator* size, unsigned threads )
    {
        const std::vector<char> sharp = sharp_edges( input, threads );
        const auto parts = support::map_chunks<std::vector<edge_radius>>(
            input.vertices().size(), 3072, threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                std::vector<edge_radius> part;
                for ( std::size_t k = begin; k < end; ++k )
                {
                    if ( !has_long_edges( input, sharp, k ) ) continue;
                    const input_triangles::corner c = input.corner_at( k );
                    const double width = triangle_width( c );
                    if ( !is_narrow( width, c, mesh, size ) ) continue;
                    for ( const index_t end_vertex : { c.b, c.c } )
                        part.push_back( { edge_key( c.a, end_vertex ), radius_ratio * width } );
                }
                return part;
            } );
        std::vector<edge_radius> radii;
        for ( const auto& part : parts ) radii.insert( radii.end(), part.begin(), part.end() );
        return radii;
    }
} // namespace tetramesh::refine
