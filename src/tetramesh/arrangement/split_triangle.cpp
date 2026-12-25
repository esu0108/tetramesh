#include "tetramesh/arrangement/split_triangle.hpp"

#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/surface/edge_flips.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace tetramesh::arrangement
{
    using geometry::point3d;
    using support::directed_edge_key;
    using support::edge_key;
    using support::triple;
    using surface::edge;

    namespace
    {
        // The parts have the orientation of the triangle.
        class triangle_parts
        {
        public:
            /// segments: the number that will be connected.
            triangle_parts( const std::vector<point3d>& points, vertex_pool& pool, const triple& triangle,
                            std::size_t segments );

            // These return false if rounding prevented them.
            [[nodiscard]] bool insert( index_t v );
            [[nodiscard]] bool connect( index_t u, index_t w );

            void improve();
            [[nodiscard]] const std::vector<triple>& triangles() const noexcept { return m_triangles; }

            // For surface::connect() and surface::improve().
            [[nodiscard]] std::vector<edge> crossing_edges( const edge& uw ) const;
            [[nodiscard]] bool cross( const edge& x, const edge& y ) const;
            [[nodiscard]] bool is_fixed( const edge& e ) const { return m_fixed.contains( edge_key( e.p, e.q ) ); }
            void fix( const edge& e ) { m_fixed.insert( edge_key( e.p, e.q ) ); }
            [[nodiscard]] std::optional<edge> opposite( const edge& e ) const;
            bool exchange( const edge& e );
            index_t split_at( const edge& e, const edge& uw );
            [[nodiscard]] bool is_better( const edge& other, const edge& e ) const;

        private:
            // Exactly for the projected points; positive for the corners of the triangle.
            [[nodiscard]] int side( index_t a, index_t b, index_t c ) const;
            [[nodiscard]] bool has_vertex( index_t v ) const;
            [[nodiscard]] std::vector<edge> all_edges() const;
            [[nodiscard]] edge nearest_edge( index_t v ) const;
            [[nodiscard]] std::vector<index_t> vertices_between( index_t u, index_t w ) const;
            [[nodiscard]] bool is_near( index_t v, const edge& e ) const;
            // False if a part would lose its orientation.
            [[nodiscard]] bool split_edge( const edge& e, index_t v );
            // Leads the fixed edge through a vertex next to it.
            [[nodiscard]] bool reroute( const edge& e, index_t v );

            // The part with the edge in this direction.
            [[nodiscard]] std::optional<std::size_t> part_with( index_t p, index_t q ) const;
            // The corner before p.
            [[nodiscard]] index_t apex( std::size_t t, index_t p ) const;
            void set_part( std::size_t t, const triple& corners );
            void add_part( const triple& corners );

            const std::vector<point3d>& m_points;
            vertex_pool& m_pool;
            int m_axis; // of the projection
            int m_orientation = 1;
            std::vector<triple> m_triangles;
            std::unordered_map<std::uint64_t, std::size_t> m_part_at; // directed_edge_key
            std::unordered_set<std::uint64_t> m_fixed;                // edge_key
            std::size_t m_splits_left; // rounding could make connect() go on
        };

        // Along the largest coordinate of the normal.
        int steepest_axis( const point3d& a, const point3d& b, const point3d& c )
        {
            const point3d n = geometry::triangle_normal( a, b, c );
            int axis = 0;
            for ( int k = 1; k < 3; ++k )
                if ( std::fabs( n[ static_cast<std::size_t>( k ) ] ) >
                     std::fabs( n[ static_cast<std::size_t>( axis ) ] ) )
                    axis = k;
            return axis;
        }

        triangle_parts::triangle_parts( const std::vector<point3d>& points, vertex_pool& pool, const triple& triangle,
                                        std::size_t segments )
            : m_points( points ), m_pool( pool ),
              m_axis( steepest_axis( points[ triangle[ 0 ] ], points[ triangle[ 1 ] ], points[ triangle[ 2 ] ] ) ),
              m_splits_left( segments * ( segments + 3 ) )
        {
            m_orientation = side( triangle[ 0 ], triangle[ 1 ], triangle[ 2 ] );
            add_part( triangle );
        }

        int triangle_parts::side( index_t a, index_t b, index_t c ) const
        {
            using geometry::drop_axis;
            return m_orientation * geometry::to_int( geometry::orient2d( drop_axis( m_points[ a ], m_axis ),
                                                                         drop_axis( m_points[ b ], m_axis ),
                                                                         drop_axis( m_points[ c ], m_axis ) ) );
        }

        bool triangle_parts::cross( const edge& x, const edge& y ) const
        {
            return side( x.p, x.q, y.p ) * side( x.p, x.q, y.q ) < 0 &&
                   side( y.p, y.q, x.p ) * side( y.p, y.q, x.q ) < 0;
        }

        bool triangle_parts::has_vertex( index_t v ) const
        {
            return std::any_of( m_triangles.begin(), m_triangles.end(),
                                [ v ]( const triple& t )
                                {
                                    return support::place_of( t, v ) < 3;
                                } );
        }

        std::vector<edge> triangle_parts::all_edges() const
        {
            std::vector<edge> out;
            for ( const triple& t : m_triangles )
                for ( std::size_t i = 0; i < 3; ++i ) out.push_back( { t[ i ], t[ ( i + 1 ) % 3 ] } );
            return out;
        }

        edge triangle_parts::nearest_edge( index_t v ) const
        {
            edge nearest{};
            double nearest2 = std::numeric_limits<double>::infinity();
            for ( const edge& e : all_edges() )
            {
                const double d2 = geometry::segment_distance2( m_points[ v ], m_points[ e.p ], m_points[ e.q ] );
                if ( d2 >= nearest2 ) continue;
                nearest2 = d2;
                nearest = e;
            }
            return nearest;
        }

        bool triangle_parts::is_near( index_t v, const edge& e ) const
        {
            return geometry::segment_distance2( m_points[ v ], m_points[ e.p ], m_points[ e.q ] ) <=
                   m_pool.distance() * m_pool.distance();
        }

        bool triangle_parts::insert( index_t v )
        {
            if ( has_vertex( v ) ) return true;
            const edge near = nearest_edge( v );
            if ( is_near( v, near ) && split_edge( near, v ) ) return true;
            for ( std::size_t t = 0; t < m_triangles.size(); ++t )
            {
                const auto [ a, b, c ] = m_triangles[ t ];
                if ( side( a, b, v ) <= 0 || side( b, c, v ) <= 0 || side( c, a, v ) <= 0 ) continue;
                set_part( t, { a, b, v } );
                add_part( { b, c, v } );
                add_part( { c, a, v } );
                return true;
            }
            return split_edge( near, v );
        }

        bool triangle_parts::split_edge( const edge& e, index_t v )
        {
            const std::array<edge, 2> directions{ e, edge{ e.q, e.p } };
            for ( const auto& [ p, q ] : directions )
                if ( const auto t = part_with( p, q ) )
                    if ( side( p, v, apex( *t, p ) ) <= 0 || side( v, q, apex( *t, p ) ) <= 0 ) return false;
            for ( const auto& [ p, q ] : directions )
                if ( const auto t = part_with( p, q ) )
                {
                    const index_t c = apex( *t, p );
                    set_part( *t, { p, v, c } );
                    add_part( { v, q, c } );
                }
            if ( m_fixed.erase( edge_key( e.p, e.q ) ) > 0 )
            {
                fix( { e.p, v } );
                fix( { v, e.q } );
            }
            return true;
        }

        bool triangle_parts::connect( index_t u, index_t w )
        {
            if ( u == w ) return true;
            index_t last = u;
            for ( const index_t v : vertices_between( u, w ) )
                if ( !surface::connect( *this, { std::exchange( last, v ), v } ) ) return false;
            return surface::connect( *this, { last, w } );
        }

        // Those on uw, in order.
        std::vector<index_t> triangle_parts::vertices_between( index_t u, index_t w ) const
        {
            const point3d ab = geometry::sub( m_points[ w ], m_points[ u ] );
            std::vector<std::pair<double, index_t>> found; // by the place along uw
            for ( const triple& t : m_triangles )
                for ( const index_t v : t )
                {
                    const double along = geometry::dot( geometry::sub( m_points[ v ], m_points[ u ] ), ab );
                    if ( v != u && v != w && along > 0 && along < geometry::dot( ab, ab ) &&
                         ( side( u, w, v ) == 0 || is_near( v, { u, w } ) ) )
                        found.push_back( { along, v } );
                }
            std::sort( found.begin(), found.end() );
            found.erase( std::unique( found.begin(), found.end() ), found.end() );
            std::vector<index_t> out;
            for ( const auto& [ along, v ] : found ) out.push_back( v );
            return out;
        }

        std::vector<edge> triangle_parts::crossing_edges( const edge& uw ) const
        {
            std::vector<edge> out;
            for ( const edge& e : all_edges() )
                if ( side( uw.p, uw.q, e.p ) > 0 && cross( uw, e ) ) out.push_back( e ); // each once
            return out;
        }

        std::optional<edge> triangle_parts::opposite( const edge& e ) const
        {
            const auto t = part_with( e.p, e.q ), other = part_with( e.q, e.p );
            if ( !t || !other ) return std::nullopt;
            return edge{ apex( *t, e.p ), apex( *other, e.q ) };
        }

        bool triangle_parts::exchange( const edge& e )
        {
            const std::size_t t = *part_with( e.p, e.q ), other = *part_with( e.q, e.p );
            const index_t c = apex( t, e.p ), d = apex( other, e.q );
            if ( side( c, e.p, d ) <= 0 || side( d, e.q, c ) <= 0 ) return false;
            set_part( t, { c, e.p, d } );
            set_part( other, { d, e.q, c } );
            return true;
        }

        index_t triangle_parts::split_at( const edge& e, const edge& uw )
        {
            if ( m_splits_left == 0 ) return invalid_index;
            --m_splits_left;
            // The same for every triangle in which the segments cross, up to rounding.
            const point3d &a = m_points[ e.p ], &c = m_points[ uw.p ];
            const point3d ab = geometry::sub( m_points[ e.q ], a ), cd = geometry::sub( m_points[ uw.q ], c );
            const point3d n = geometry::cross( ab, cd );
            const double share =
                geometry::dot( geometry::cross( geometry::sub( c, a ), cd ), n ) / geometry::dot( n, n );
            const index_t v = m_pool.add( geometry::add( a, geometry::scale( ab, share ) ) );
            if ( v == e.p || v == e.q ) return v;
            return ( has_vertex( v ) ? reroute( e, v ) : split_edge( e, v ) ) ? v : invalid_index;
        }

        bool triangle_parts::reroute( const edge& e, index_t v )
        {
            m_fixed.erase( edge_key( e.p, e.q ) );
            return surface::connect( *this, { e.p, v } ) && surface::connect( *this, { v, e.q } );
        }

        void triangle_parts::improve()
        {
            surface::improve( *this, all_edges() );
        }

        bool triangle_parts::is_better( const edge& other, const edge& e ) const
        {
            const double sum = geometry::cotangent( m_points[ other.p ], m_points[ e.p ], m_points[ e.q ] ) +
                               geometry::cotangent( m_points[ other.q ], m_points[ e.p ], m_points[ e.q ] );
            constexpr double tolerance = 1e-9;
            if ( std::fabs( sum ) > tolerance ) return sum < 0;
            // On a circle: the smallest vertex decides, for the same result everywhere.
            return std::min( other.p, other.q ) < std::min( e.p, e.q );
        }

        std::optional<std::size_t> triangle_parts::part_with( index_t p, index_t q ) const
        {
            const auto found = m_part_at.find( directed_edge_key( p, q ) );
            return found == m_part_at.end() ? std::nullopt : std::optional( found->second );
        }

        index_t triangle_parts::apex( std::size_t t, index_t p ) const
        {
            return m_triangles[ t ][ ( support::place_of( m_triangles[ t ], p ) + 2 ) % 3 ];
        }

        void triangle_parts::set_part( std::size_t t, const triple& corners )
        {
            const triple old = std::exchange( m_triangles[ t ], corners );
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const auto found = m_part_at.find( directed_edge_key( old[ i ], old[ ( i + 1 ) % 3 ] ) );
                if ( found != m_part_at.end() && found->second == t ) m_part_at.erase( found );
            }
            for ( std::size_t i = 0; i < 3; ++i )
                m_part_at[ directed_edge_key( corners[ i ], corners[ ( i + 1 ) % 3 ] ) ] = t;
        }

        void triangle_parts::add_part( const triple& corners )
        {
            m_triangles.push_back( corners );
            set_part( m_triangles.size() - 1, corners );
        }
    } // namespace

    std::optional<std::vector<triple>> split_triangle( const std::vector<point3d>& points, vertex_pool& pool,
                                                       const triple& triangle,
                                                       std::span<const std::array<index_t, 2>> segments )
    {
        triangle_parts parts( points, pool, triangle, segments.size() );
        for ( const auto& [ u, w ] : segments )
            if ( !parts.insert( u ) || !parts.insert( w ) ) return std::nullopt;
        for ( const auto& [ u, w ] : segments )
            if ( !parts.connect( u, w ) ) return std::nullopt;
        parts.improve();
        return parts.triangles();
    }

    std::size_t split_triangles( working_surface& s, vertex_pool& pool,
                                 const std::vector<std::vector<std::array<index_t, 2>>>& segments,
                                 std::vector<char>* marked )
    {
        std::size_t count = 0;
        for ( std::size_t t = 0; t < segments.size(); ++t )
        {
            if ( segments[ t ].empty() ) continue;
            const auto parts = split_triangle( s.points, pool, s.triangles[ t ], segments[ t ] );
            if ( !parts || parts->size() == 1 ) continue;
            ++count;
            s.triangles[ t ] = parts->front();
            for ( const triple& part : std::span( *parts ).subspan( 1 ) )
            {
                s.add_part( t, part );
                if ( marked != nullptr ) marked->push_back( char{ ( *marked )[ t ] } );
            }
        }
        return count;
    }
} // namespace tetramesh::arrangement
