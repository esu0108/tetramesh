#include "tetramesh/surface/clip_by_volume.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>

namespace tetramesh::surface
{
    using geometry::add;
    using geometry::point3d;
    using geometry::scale;
    using geometry::sub;

    namespace
    {
        double height( const half_space& side, const point3d& p )
        {
            return geometry::dot( side.normal, p ) - side.offset;
        }

        // False only if all of the triangle is outside of one half-space.
        bool is_near( const split_surface& surface, index_t source, const half_spaces& volume )
        {
            const auto& corners = surface.input_triangle( source );
            const auto is_outside = [ & ]( const half_space& side )
            {
                return std::ranges::all_of( corners,
                                            [ & ]( index_t v )
                                            {
                                                return height( side, surface.point( v ) ) > 0;
                                            } );
            };
            return std::ranges::none_of( volume, is_outside );
        }

        // The part of an input triangle in the volume; no corners if there is none.
        outline_loop clip( const split_surface& surface, index_t source, const half_spaces& volume )
        {
            constexpr std::size_t volume_side = 3;
            struct clip_vertex
            {
                point3d weights;       // of the corners of the triangle
                std::size_t next_line; // to the next vertex: an edge of the triangle or volume_side
            };
            const auto& corners = surface.input_triangle( source );
            std::vector<clip_vertex> polygon{ { { 1, 0, 0 }, 0 }, { { 0, 1, 0 }, 1 }, { { 0, 0, 1 }, 2 } };
            std::vector<clip_vertex> clipped;
            for ( const half_space& side : volume )
            {
                const point3d at{ height( side, surface.point( corners[ 0 ] ) ),
                                  height( side, surface.point( corners[ 1 ] ) ),
                                  height( side, surface.point( corners[ 2 ] ) ) };
                clipped.clear();
                for ( std::size_t k = 0; k < polygon.size(); ++k )
                {
                    const clip_vertex &p = polygon[ k ], &q = polygon[ ( k + 1 ) % polygon.size() ];
                    const double hp = geometry::dot( at, p.weights ), hq = geometry::dot( at, q.weights );
                    if ( hp <= 0 ) clipped.push_back( p );
                    if ( ( hp <= 0 ) == ( hq <= 0 ) ) continue;
                    const point3d x = add( p.weights, scale( sub( q.weights, p.weights ), hp / ( hp - hq ) ) );
                    clipped.push_back( { x, hp <= 0 ? volume_side : p.next_line } );
                }
                polygon.swap( clipped );
            }
            if ( polygon.size() < 3 ) return {};
            outline_loop out;
            for ( std::size_t k = 0; k < polygon.size(); ++k )
            {
                const auto& [ weights, next ] = polygon[ k ];
                const std::size_t previous = polygon[ ( k + polygon.size() - 1 ) % polygon.size() ].next_line;
                outline_corner c;
                c.at = split_surface::position_of( weights[ 1 ], weights[ 2 ] );
                c.along_volume = next == volume_side;
                if ( previous != volume_side && next != volume_side )
                    c.place = corner_place::at_corner;
                else if ( previous != volume_side || next != volume_side )
                    c.place = corner_place::on_edge;
                // Edge i begins at corner i.
                if ( c.place != corner_place::inside ) c.index = next != volume_side ? next : previous;
                out.push_back( c );
            }
            return out;
        }
    } // namespace

    std::vector<index_t> triangles_near( const split_surface& surface, std::span<const half_spaces> volumes )
    {
        std::vector<index_t> out;
        for ( index_t source = 0; source < surface.input_triangle_count(); ++source )
            if ( std::ranges::any_of( volumes,
                                      [ & ]( const half_spaces& volume )
                                      {
                                          return is_near( surface, source, volume );
                                      } ) )
                out.push_back( source );
        return out;
    }

    std::vector<outline> clip_by_volume( const split_surface& surface, const half_spaces& volume )
    {
        std::vector<outline> out;
        for ( index_t source = 0; source < surface.input_triangle_count(); ++source )
        {
            if ( !is_near( surface, source, volume ) ) continue;
            outline_loop loop = clip( surface, source, volume );
            if ( !loop.empty() ) out.push_back( { source, { std::move( loop ) } } );
        }
        return out;
    }
} // namespace tetramesh::surface
