#include "tetramesh/surface/outline_marker.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <utility>

namespace tetramesh::surface
{
    using geometry::point3d;
    using geometry::sub;

    std::size_t outline_marker::mark( std::span<const outline> outlines, std::int32_t surface_id )
    {
        m_surface.release_fixed_edges();
        std::vector<polygons> vertices; // per corner
        for ( const outline& o : outlines )
        {
            polygons& of = vertices.emplace_back();
            for ( const outline_loop& loop : o.loops ) of.emplace_back( loop.size(), invalid_index );
        }
        // First those that input triangles share.
        for ( const corner_place place : { corner_place::at_corner, corner_place::on_edge, corner_place::inside } )
            for ( std::size_t i = 0; i < outlines.size(); ++i ) place_corners( outlines[ i ], place, vertices[ i ] );
        std::size_t count = 0;
        for ( std::size_t i = 0; i < outlines.size(); ++i )
        {
            const index_t source = outlines[ i ].source;
            polygons connected;
            for ( std::size_t l = 0; l < vertices[ i ].size(); ++l )
                connected.push_back( connect( source, outlines[ i ].loops[ l ], vertices[ i ][ l ] ) );
            m_surface.improve( source );
            for ( const index_t t : m_surface.parts( source ) )
            {
                if ( !contains_center( source, connected, t ) ) continue;
                m_surface.set_surface_id( t, surface_id );
                ++count;
            }
        }
        return count;
    }

    void outline_marker::place_corners( const outline& o, corner_place place, polygons& vertices )
    {
        for ( std::size_t l = 0; l < o.loops.size(); ++l )
            for ( std::size_t k = 0; k < o.loops[ l ].size(); ++k )
            {
                const outline_corner& c = o.loops[ l ][ k ];
                if ( c.place == place ) vertices[ l ][ k ] = vertex_at( o.source, c );
            }
    }

    index_t outline_marker::vertex_at( index_t source, const outline_corner& c )
    {
        if ( const auto known = m_common.find( c.common ); known != m_common.end() ) return known->second;
        index_t v = invalid_index;
        switch ( c.place )
        {
        case corner_place::inside:
            v = vertex_inside( source, c.at );
            break;
        case corner_place::on_edge:
            v = vertex_on_edge( source, c.index, m_surface.point_at( source, c.at ) );
            break;
        case corner_place::at_corner:
            v = m_surface.input_triangle( source )[ c.index ];
            break;
        }
        if ( c.common != invalid_index ) m_common.emplace( c.common, v );
        if ( m_avoided.contains( c.common ) ) m_avoided_vertices.insert( v );
        return v;
    }

    bool outline_marker::can_move_onto( index_t v, double distance2 ) const
    {
        const double farthest = m_avoided_vertices.contains( v ) ? m_rounding : m_tolerance;
        return distance2 <= farthest * farthest;
    }

    template <class Filter>
    std::optional<index_t> outline_marker::nearest_vertex( index_t source, const point3d& p, Filter&& filter ) const
    {
        std::optional<index_t> nearest;
        double nearest2 = m_tolerance * m_tolerance;
        for ( const index_t t : m_surface.parts( source ) )
            for ( const index_t v : m_surface.triangles()[ t ] )
            {
                const double d2 = geometry::point_distance2( p, m_surface.point( v ) );
                if ( d2 > nearest2 || !can_move_onto( v, d2 ) || !filter( v ) ) continue;
                nearest2 = d2;
                nearest = v;
            }
        return nearest;
    }

    template <class Filter>
    std::optional<outline_marker::edge> outline_marker::nearest_edge( index_t source, const point3d& p,
                                                                    double distance, Filter&& filter ) const
    {
        std::optional<edge> nearest;
        double nearest2 = distance * distance;
        for ( const index_t t : m_surface.parts( source ) )
        {
            const auto& corners = m_surface.triangles()[ t ];
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const edge e{ corners[ i ], corners[ ( i + 1 ) % 3 ] };
                const double d2 = geometry::segment_distance2( p, m_surface.point( e.a ), m_surface.point( e.b ) );
                if ( d2 > nearest2 || !filter( e ) ) continue;
                nearest2 = d2;
                nearest = e;
            }
        }
        return nearest;
    }

    index_t outline_marker::split( const edge& e, const point3d& p )
    {
        const point3d &a = m_surface.point( e.a ), &b = m_surface.point( e.b );
        const point3d ab = sub( b, a );
        const double share = std::clamp( geometry::dot( sub( p, a ), ab ) / geometry::dot( ab, ab ), 0.0, 1.0 );
        return m_surface.split_edge( e.a, e.b, share ).value_or( share < 0.5 ? e.a : e.b );
    }

    index_t outline_marker::vertex_on_edge( index_t source, std::size_t input_edge, const point3d& p )
    {
        const auto& corners = m_surface.input_triangle( source );
        const index_t a = corners[ input_edge ], b = corners[ ( input_edge + 1 ) % 3 ];
        const auto on_edge = [ & ]( index_t v )
        {
            return m_surface.is_on_input_edge( v, a, b );
        };
        if ( const auto v = nearest_vertex( source, p, on_edge ) ) return *v;
        const auto e = nearest_edge( source, p, std::numeric_limits<double>::infinity(),
                                     [ & ]( const edge& x )
                                     {
                                         return on_edge( x.a ) && on_edge( x.b );
                                     } );
        return split( *e, p );
    }

    index_t outline_marker::vertex_inside( index_t source, const triangle_position& at )
    {
        const point3d p = m_surface.point_at( source, at );
        const auto any = []( const auto& )
        {
            return true;
        };
        // Next to an edge that stays, the outline would leave a narrow gap.
        const auto kept = nearest_edge( source, p, m_tolerance,
                                        [ & ]( const edge& e )
                                        {
                                            return m_surface.separates( e.a, e.b );
                                        } );
        if ( kept )
        {
            const auto end = nearest_vertex( source, p,
                                             [ & ]( index_t v )
                                             {
                                                 return v == kept->a || v == kept->b;
                                             } );
            return end ? *end : split( *kept, p );
        }
        if ( const auto v = nearest_vertex( source, p, any ) ) return *v;
        if ( const auto e = nearest_edge( source, p, m_rounding, any ) ) return split( *e, p );
        const index_t v = m_surface.split_triangle( part_around( source, at ), at );
        m_surface.improve( source );
        return v;
    }

    index_t outline_marker::part_around( index_t source, const triangle_position& at ) const
    {
        const auto& parts = m_surface.parts( source );
        return *std::find_if( parts.begin(), parts.end(),
                              [ & ]( index_t t )
                              {
                                  std::array<triangle_position, 3> corners;
                                  for ( std::size_t i = 0; i < 3; ++i )
                                      corners[ i ] =
                                          m_surface.position_in( source, m_surface.triangles()[ t ][ i ] );
                                  return orientation( corners[ 0 ], corners[ 1 ], at ) >= 0 &&
                                         orientation( corners[ 1 ], corners[ 2 ], at ) >= 0 &&
                                         orientation( corners[ 2 ], corners[ 0 ], at ) >= 0;
                              } );
    }

    std::vector<index_t> outline_marker::connect( index_t source, const outline_loop& loop,
                                                  const std::vector<index_t>& vertices )
    {
        std::vector<index_t> polygon;
        for ( std::size_t k = 0; k < loop.size(); ++k )
        {
            const index_t u = vertices[ k ], w = vertices[ ( k + 1 ) % loop.size() ];
            if ( u == w ) continue;
            polygon.push_back( u );
            if ( !loop[ k ].along_volume ) continue;
            const std::vector<index_t> between = path_between( source, u, w );
            polygon.insert( polygon.end(), between.begin(), between.end() );
            index_t last = u;
            for ( const index_t v : between ) m_surface.connect( source, std::exchange( last, v ), v );
            m_surface.connect( source, last, w );
        }
        return polygon;
    }

    std::vector<index_t> outline_marker::path_between( index_t source, index_t u, index_t w )
    {
        const auto [ found, added ] = m_paths.try_emplace( std::minmax( u, w ) );
        if ( added ) found->second = vertices_between( source, found->first.first, found->first.second );
        std::vector<index_t> out = found->second;
        if ( u > w ) std::reverse( out.begin(), out.end() );
        return out;
    }

    std::vector<index_t> outline_marker::vertices_between( index_t source, index_t u, index_t w ) const
    {
        const point3d &a = m_surface.point( u ), &b = m_surface.point( w );
        const point3d ab = sub( b, a );
        std::vector<std::pair<double, index_t>> found; // by the place along uw
        for ( const index_t t : m_surface.parts( source ) )
            for ( const index_t v : m_surface.triangles()[ t ] )
            {
                const point3d& p = m_surface.point( v );
                const double along = geometry::dot( sub( p, a ), ab );
                if ( v != u && v != w && along > 0 && along < geometry::dot( ab, ab ) &&
                     can_move_onto( v, geometry::segment_distance2( p, a, b ) ) )
                    found.push_back( { along, v } );
            }
        std::sort( found.begin(), found.end() );
        found.erase( std::unique( found.begin(), found.end() ), found.end() );
        std::vector<index_t> out;
        for ( const auto& [ along, v ] : found ) out.push_back( v );
        return out;
    }

    // By the winding number.
    bool outline_marker::contains_center( index_t source, const polygons& outline, index_t t ) const
    {
        // Times 3, to be exact.
        const auto position = [ & ]( index_t v )
        {
            const triangle_position at = m_surface.position_in( source, v );
            return triangle_position{ 3 * at.t, 3 * at.s };
        };
        triangle_position center;
        for ( const index_t v : m_surface.triangles()[ t ] )
        {
            const triangle_position at = m_surface.position_in( source, v );
            center.t += at.t;
            center.s += at.s;
        }
        int winding = 0;
        for ( const std::vector<index_t>& polygon : outline )
            for ( std::size_t k = 0; k < polygon.size(); ++k )
            {
                const triangle_position a = position( polygon[ k ] );
                const triangle_position b = position( polygon[ ( k + 1 ) % polygon.size() ] );
                if ( a.s <= center.s && b.s > center.s && orientation( a, b, center ) > 0 ) ++winding;
                if ( a.s > center.s && b.s <= center.s && orientation( a, b, center ) < 0 ) --winding;
            }
        return winding > 0;
    }
} // namespace tetramesh::surface
