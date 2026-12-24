#include "tetramesh/surface/mark_volume.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace tetramesh::surface
{
    using geometry::add;
    using geometry::point3d;
    using geometry::scale;
    using geometry::sub;

    namespace
    {
        // For each input triangle: clips it by the volume, makes the corners of the result
        // vertices and its sides edges.
        class volume_marker
        {
        public:
            volume_marker( split_surface& surface, std::span<const half_space> sides, double tolerance )
                : m_surface( surface ), m_sides( sides ), m_rounding( 4 * surface.rounding() ),
                  m_tolerance( std::max( tolerance, m_rounding ) )
            {
            }

            std::size_t mark( std::int32_t surface_id );

        private:
            struct outline_corner
            {
                triangle_position at;
                // The edge of the input triangle that it is on (2: at a corner of it).
                std::size_t input_edges = 0;
                std::size_t input_edge = 0;
                bool along_volume = false; // the side to the next corner is one of the volume
                index_t vertex = invalid_index;
            };
            struct outline
            {
                index_t source;
                std::vector<outline_corner> corners;
            };

            [[nodiscard]] bool may_touch( index_t source ) const;
            [[nodiscard]] outline clip( index_t source ) const;

            // These return the vertex, which can be up to the tolerance away.
            [[nodiscard]] index_t vertex_on_edge( index_t source, std::size_t input_edge, const point3d& p );
            [[nodiscard]] index_t vertex_inside( index_t source, const triangle_position& at );

            struct edge
            {
                index_t a;
                index_t b;
            };
            [[nodiscard]] index_t split( const edge& e, const point3d& p );
            // The nearest one within the distance.
            template <class Filter>
            [[nodiscard]] std::optional<index_t> nearest_vertex( index_t source, const point3d& p,
                                                                 Filter&& filter ) const;
            template <class Filter>
            [[nodiscard]] std::optional<edge> nearest_edge( index_t source, const point3d& p, double distance,
                                                            Filter&& filter ) const;
            [[nodiscard]] index_t part_around( index_t source, const triangle_position& at ) const;

            // Connects the corners, through the vertices within the tolerance of the sides.
            // Returns all vertices of the outline in order.
            [[nodiscard]] std::vector<index_t> connect( const outline& o );
            [[nodiscard]] std::vector<index_t> vertices_between( index_t source, index_t u, index_t w ) const;
            [[nodiscard]] bool contains_center( index_t source, const std::vector<index_t>& polygon, index_t t ) const;

            [[nodiscard]] double height( const half_space& side, index_t v ) const
            {
                return geometry::dot( side.normal, m_surface.point( v ) ) - side.offset;
            }

            split_surface& m_surface;
            std::span<const half_space> m_sides;
            double m_rounding;
            double m_tolerance;
        };

        std::size_t volume_marker::mark( std::int32_t surface_id )
        {
            m_surface.release_fixed_edges();
            std::vector<outline> outlines;
            for ( index_t source = 0; source < m_surface.input_triangle_count(); ++source )
            {
                if ( !may_touch( source ) ) continue;
                outline o = clip( source );
                if ( o.corners.size() >= 3 ) outlines.push_back( std::move( o ) );
            }
            // Those on edges first: the neighbors share them.
            for ( outline& o : outlines )
                for ( outline_corner& c : o.corners )
                    if ( c.input_edges == 1 )
                        c.vertex = vertex_on_edge( o.source, c.input_edge, m_surface.point_at( o.source, c.at ) );
                    else if ( c.input_edges == 2 )
                        c.vertex = m_surface.input_triangle( o.source )[ c.input_edge ];
            for ( outline& o : outlines )
                for ( outline_corner& c : o.corners )
                    if ( c.input_edges == 0 ) c.vertex = vertex_inside( o.source, c.at );
            std::size_t count = 0;
            for ( const outline& o : outlines )
            {
                const std::vector<index_t> polygon = connect( o );
                m_surface.improve( o.source );
                for ( const index_t t : m_surface.parts( o.source ) )
                {
                    if ( !contains_center( o.source, polygon, t ) ) continue;
                    m_surface.set_surface_id( t, surface_id );
                    ++count;
                }
            }
            return count;
        }

        bool volume_marker::may_touch( index_t source ) const
        {
            const auto& corners = m_surface.input_triangle( source );
            return std::none_of( m_sides.begin(), m_sides.end(),
                                 [ & ]( const half_space& side )
                                 {
                                     return std::all_of( corners.begin(), corners.end(),
                                                         [ & ]( index_t v )
                                                         {
                                                             return height( side, v ) > m_tolerance;
                                                         } );
                                 } );
        }

        volume_marker::outline volume_marker::clip( index_t source ) const
        {
            constexpr std::size_t volume_side = 3;
            struct clip_vertex
            {
                point3d weights;       // of the corners of the triangle
                std::size_t next_line; // to the next vertex: an edge of the triangle or volume_side
            };
            const auto& corners = m_surface.input_triangle( source );
            std::vector<clip_vertex> polygon{ { { 1, 0, 0 }, 0 }, { { 0, 1, 0 }, 1 }, { { 0, 0, 1 }, 2 } };
            std::vector<clip_vertex> clipped;
            for ( const half_space& side : m_sides )
            {
                const point3d at{ height( side, corners[ 0 ] ), height( side, corners[ 1 ] ),
                                  height( side, corners[ 2 ] ) };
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
            outline out{ source, {} };
            for ( std::size_t k = 0; k < polygon.size(); ++k )
            {
                const auto& [ weights, next ] = polygon[ k ];
                const std::size_t previous = polygon[ ( k + polygon.size() - 1 ) % polygon.size() ].next_line;
                outline_corner c;
                c.at = split_surface::position_of( weights[ 1 ], weights[ 2 ] );
                c.along_volume = next == volume_side;
                c.input_edges = ( previous != volume_side ? 1u : 0u ) + ( next != volume_side ? 1u : 0u );
                c.input_edge = next != volume_side ? next : previous;
                out.corners.push_back( c );
            }
            return out;
        }

        template <class Filter>
        std::optional<index_t> volume_marker::nearest_vertex( index_t source, const point3d& p, Filter&& filter ) const
        {
            std::optional<index_t> nearest;
            double nearest2 = m_tolerance * m_tolerance;
            for ( const index_t t : m_surface.parts( source ) )
                for ( const index_t v : m_surface.triangles()[ t ] )
                {
                    const double d2 = geometry::point_distance2( p, m_surface.point( v ) );
                    if ( d2 > nearest2 || !filter( v ) ) continue;
                    nearest2 = d2;
                    nearest = v;
                }
            return nearest;
        }

        template <class Filter>
        std::optional<volume_marker::edge> volume_marker::nearest_edge( index_t source, const point3d& p,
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

        index_t volume_marker::split( const edge& e, const point3d& p )
        {
            const point3d &a = m_surface.point( e.a ), &b = m_surface.point( e.b );
            const point3d ab = sub( b, a );
            const double share = std::clamp( geometry::dot( sub( p, a ), ab ) / geometry::dot( ab, ab ), 0.0, 1.0 );
            return m_surface.split_edge( e.a, e.b, share ).value_or( share < 0.5 ? e.a : e.b );
        }

        index_t volume_marker::vertex_on_edge( index_t source, std::size_t input_edge, const point3d& p )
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

        index_t volume_marker::vertex_inside( index_t source, const triangle_position& at )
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

        index_t volume_marker::part_around( index_t source, const triangle_position& at ) const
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

        std::vector<index_t> volume_marker::connect( const outline& o )
        {
            std::vector<index_t> polygon;
            for ( std::size_t k = 0; k < o.corners.size(); ++k )
            {
                const index_t u = o.corners[ k ].vertex, w = o.corners[ ( k + 1 ) % o.corners.size() ].vertex;
                if ( u == w ) continue;
                polygon.push_back( u );
                if ( !o.corners[ k ].along_volume ) continue;
                const std::vector<index_t> between = vertices_between( o.source, u, w );
                polygon.insert( polygon.end(), between.begin(), between.end() );
                index_t last = u;
                for ( const index_t v : between ) m_surface.connect( o.source, std::exchange( last, v ), v );
                m_surface.connect( o.source, last, w );
            }
            return polygon;
        }

        std::vector<index_t> volume_marker::vertices_between( index_t source, index_t u, index_t w ) const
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
                         geometry::segment_distance2( p, a, b ) <= m_tolerance * m_tolerance )
                        found.push_back( { along, v } );
                }
            std::sort( found.begin(), found.end() );
            found.erase( std::unique( found.begin(), found.end() ), found.end() );
            std::vector<index_t> out;
            for ( const auto& [ along, v ] : found ) out.push_back( v );
            return out;
        }

        // By the winding number.
        bool volume_marker::contains_center( index_t source, const std::vector<index_t>& polygon, index_t t ) const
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
            for ( std::size_t k = 0; k < polygon.size(); ++k )
            {
                const triangle_position a = position( polygon[ k ] );
                const triangle_position b = position( polygon[ ( k + 1 ) % polygon.size() ] );
                if ( a.s <= center.s && b.s > center.s && orientation( a, b, center ) > 0 ) ++winding;
                if ( a.s > center.s && b.s <= center.s && orientation( a, b, center ) < 0 ) --winding;
            }
            return winding > 0;
        }
    } // namespace

    std::size_t mark_volume( split_surface& surface, std::span<const half_space> sides, double tolerance,
                             std::int32_t surface_id )
    {
        return volume_marker( surface, sides, tolerance ).mark( surface_id );
    }
} // namespace tetramesh::surface
