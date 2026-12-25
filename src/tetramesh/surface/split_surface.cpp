#include "tetramesh/surface/split_surface.hpp"

#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/surface/edge_flips.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace tetramesh::surface
{
    using geometry::add;
    using geometry::point3d;
    using geometry::scale;
    using geometry::sub;

    namespace
    {
        constexpr int resolution_bits = 25;
        constexpr std::int64_t resolution = std::int64_t{ 1 } << resolution_bits;

        double largest_of( std::span<const double> coordinates )
        {
            double largest = 0;
            for ( const double c : coordinates ) largest = std::max( largest, std::fabs( c ) );
            return largest;
        }

        bool has( const split_surface::triangle& t, index_t v )
        {
            return t[ 0 ] == v || t[ 1 ] == v || t[ 2 ] == v;
        }

        index_t index_of( std::size_t i )
        {
            if ( i >= invalid_index ) throw std::length_error( "split_surface: too many elements for 32-bit indices" );
            return static_cast<index_t>( i );
        }

        // The vector v times t, in units of 1 / resolution.
        point3d part_of( const point3d& v, std::int64_t t )
        {
            return scale( v, static_cast<double>( t ) / static_cast<double>( resolution ) );
        }
    } // namespace

    double split_surface::rounding() const noexcept
    {
        return m_largest / static_cast<double>( resolution );
    }

    std::int64_t orientation( const triangle_position& a, const triangle_position& b, const triangle_position& c )
    {
        return ( b.t - a.t ) * ( c.s - a.s ) - ( b.s - a.s ) * ( c.t - a.t );
    }

    std::array<bool, 3> input_edges_at( const triangle_position& at )
    {
        return { at.s == 0, at.t + at.s == resolution, at.t == 0 };
    }

    split_surface::split_surface( const surface_mesh_view& input, double coplanar_tolerance )
        : m_largest( largest_of( input.coordinates ) ), m_coplanar_tolerance( coplanar_tolerance * m_largest ),
          m_input( input.triangles.size() / 3 ), m_input_segments( input.segments.begin(), input.segments.end() ),
          m_points( geometry::to_points( input.coordinates ) )
    {
        m_origins.resize( m_points.size() );
        m_around.resize( m_points.size() );
        for ( std::size_t t = 0; t < m_input.size(); ++t )
        {
            const index_t index = index_of( t );
            for ( std::size_t i = 0; i < 3; ++i )
            {
                m_input[ t ][ i ] = input.triangles[ 3 * t + i ];
                m_around[ m_input[ t ][ i ] ].push_back( index );
            }
            m_sources.push_back( index );
            m_parts.push_back( { index } );
        }
        m_surface_ids.assign( input.surface_ids.begin(), input.surface_ids.end() );
        m_surface_ids.resize( m_input.size() );
        m_triangles = m_input;
    }

    split_surface split_surface::unsplit_part( std::span<const index_t> sources ) const
    {
        std::vector<index_t> vertices;
        for ( const index_t source : sources )
            vertices.insert( vertices.end(), m_input[ source ].begin(), m_input[ source ].end() );
        // In their order, on which the places on edges depend.
        std::sort( vertices.begin(), vertices.end() );
        vertices.erase( std::unique( vertices.begin(), vertices.end() ), vertices.end() );
        std::vector<double> coordinates;
        for ( const index_t v : vertices )
            coordinates.insert( coordinates.end(), m_points[ v ].begin(), m_points[ v ].end() );
        std::vector<index_t> triangles;
        for ( const index_t source : sources )
            for ( const index_t v : m_input[ source ] )
                triangles.push_back( static_cast<index_t>( std::lower_bound( vertices.begin(), vertices.end(), v ) -
                                                           vertices.begin() ) );
        split_surface out( { coordinates, triangles }, 0 );
        out.m_largest = m_largest;
        out.m_coplanar_tolerance = m_coplanar_tolerance;
        return out;
    }

    triangle_position split_surface::position_of( double t, double s )
    {
        return { std::llround( t * static_cast<double>( resolution ) ),
                 std::llround( s * static_cast<double>( resolution ) ) };
    }

    triangle_position split_surface::position_in( index_t source, index_t v ) const
    {
        const auto corner = [ & ]( index_t x )
        {
            const triangle& t = m_input[ source ];
            return triangle_position{ x == t[ 1 ] ? resolution : 0, x == t[ 2 ] ? resolution : 0 };
        };
        if ( const auto* x = std::get_if<triangle_point>( &m_origins[ v ] ) ) return x->at;
        if ( const auto* x = std::get_if<edge_point>( &m_origins[ v ] ) )
        {
            const triangle_position a = corner( x->a ), b = corner( x->b );
            return { a.t + ( b.t - a.t ) / resolution * x->t, a.s + ( b.s - a.s ) / resolution * x->t };
        }
        return corner( v );
    }

    point3d split_surface::point_at( index_t source, const triangle_position& at ) const
    {
        const auto& [ a, b, c ] = m_input[ source ];
        const point3d &pa = m_points[ a ], &pb = m_points[ b ], &pc = m_points[ c ];
        return add( pa, add( part_of( sub( pb, pa ), at.t ), part_of( sub( pc, pa ), at.s ) ) );
    }

    point3d split_surface::point_of( const edge_point& x ) const
    {
        return add( m_points[ x.a ], part_of( sub( m_points[ x.b ], m_points[ x.a ] ), x.t ) );
    }

    std::optional<std::int64_t> split_surface::place_on_edge( index_t v, index_t a, index_t b ) const
    {
        if ( v == a ) return 0;
        if ( v == b ) return resolution;
        const auto* x = std::get_if<edge_point>( &m_origins[ v ] );
        return x != nullptr && x->a == a && x->b == b ? std::optional( x->t ) : std::nullopt;
    }

    bool split_surface::is_on_input_edge( index_t v, index_t a, index_t b ) const
    {
        return place_on_edge( v, std::min( a, b ), std::max( a, b ) ).has_value();
    }

    bool split_surface::separates( index_t p, index_t q ) const
    {
        std::vector<index_t> at_edge;
        for ( const index_t t : m_around[ p ] )
            if ( has( m_triangles[ t ], q ) ) at_edge.push_back( t );
        if ( at_edge.size() != 2 ) return true;
        const index_t t = at_edge[ 0 ], other = at_edge[ 1 ];
        if ( m_surface_ids[ t ] != m_surface_ids[ other ] ) return true;
        if ( m_sources[ t ] == m_sources[ other ] ) return false;
        // Not the parts, which can be too small for an exact normal.
        return !are_coplanar( m_input[ m_sources[ t ] ], m_input[ m_sources[ other ] ] );
    }

    bool split_surface::are_coplanar( const triangle& t, const triangle& u ) const
    {
        const auto is_in_plane = [ & ]( const triangle& plane, const triangle& other )
        {
            const point3d& corner = m_points[ plane[ 0 ] ];
            const auto normal = geometry::unit_vector(
                geometry::triangle_normal( corner, m_points[ plane[ 1 ] ], m_points[ plane[ 2 ] ] ) );
            const auto is_near = [ & ]( index_t v )
            {
                return std::fabs( geometry::dot( *normal, sub( m_points[ v ], corner ) ) ) <= m_coplanar_tolerance;
            };
            return normal && std::ranges::all_of( other, is_near );
        };
        return is_in_plane( t, u ) || is_in_plane( u, t );
    }

    std::optional<split_surface::edge_part> split_surface::shared_edge( index_t p, index_t q ) const
    {
        const auto is_input = [ this ]( index_t v )
        {
            return std::holds_alternative<input_vertex>( m_origins[ v ] );
        };
        if ( is_input( p ) && is_input( q ) )
            return p < q ? edge_part{ p, q, 0, resolution } : edge_part{ q, p, resolution, 0 };
        const auto* on = std::get_if<edge_point>( &m_origins[ is_input( p ) ? q : p ] );
        if ( on == nullptr ) return std::nullopt;
        const auto at_p = place_on_edge( p, on->a, on->b ), at_q = place_on_edge( q, on->a, on->b );
        if ( !at_p || !at_q ) return std::nullopt;
        return edge_part{ on->a, on->b, *at_p, *at_q };
    }

    split_surface::origin split_surface::point_between( index_t source, index_t p, index_t q, double share ) const
    {
        const auto between = [ share ]( std::int64_t a, std::int64_t b )
        {
            return a + std::llround( share * static_cast<double>( b - a ) );
        };
        if ( const auto on = shared_edge( p, q ) ) return edge_point{ on->a, on->b, between( on->p, on->q ) };
        const triangle_position a = position_in( source, p ), b = position_in( source, q );
        return triangle_point{ source, { between( a.t, b.t ), between( a.s, b.s ) } };
    }

    std::optional<index_t> split_surface::split_edge( index_t p, index_t q, double share )
    {
        std::vector<index_t> split;
        for ( const index_t t : m_around[ p ] )
            if ( has( m_triangles[ t ], q ) ) split.push_back( t );
        const origin o = point_between( m_sources[ split.front() ], p, q, share );
        const auto* inner = std::get_if<triangle_point>( &o );
        const point3d x =
            inner != nullptr ? point_at( inner->source, inner->at ) : point_of( std::get<edge_point>( o ) );
        if ( x == m_points[ p ] || x == m_points[ q ] ) return std::nullopt;
        if ( inner != nullptr )
        {
            // The new vertex is rounded, so it can be off the edge.
            for ( const index_t t : split )
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const index_t a = m_triangles[ t ][ i ], b = m_triangles[ t ][ ( i + 1 ) % 3 ];
                    const bool is_split = ( a == p && b == q ) || ( a == q && b == p );
                    if ( !is_split && orientation( position_in( inner->source, a ), position_in( inner->source, b ),
                                                   inner->at ) <= 0 )
                        return std::nullopt;
                }
        }
        const index_t v = add_vertex( o, x );
        for ( const index_t t : split )
        {
            triangle first = m_triangles[ t ], second = first;
            std::replace( first.begin(), first.end(), q, v );
            std::replace( second.begin(), second.end(), p, v );
            set_corners( t, first );
            add_triangle_like( t, second );
        }
        if ( m_fixed_edges.erase( support::edge_key( p, q ) ) > 0 )
        {
            m_fixed_edges.insert( support::edge_key( p, v ) );
            m_fixed_edges.insert( support::edge_key( v, q ) );
        }
        return v;
    }

    index_t split_surface::split_triangle( index_t t, const triangle_position& at )
    {
        const index_t source = m_sources[ t ];
        const index_t v = add_vertex( triangle_point{ source, at }, point_at( source, at ) );
        const auto [ a, b, c ] = m_triangles[ t ];
        set_corners( t, { a, b, v } );
        add_triangle_like( t, { b, c, v } );
        add_triangle_like( t, { c, a, v } );
        return v;
    }

    class split_surface::part_triangulation
    {
    public:
        part_triangulation( split_surface& surface, index_t source ) : m_surface( surface ), m_source( source ) {}

        [[nodiscard]] std::vector<edge> all_edges() const
        {
            std::vector<edge> out;
            for ( const index_t t : m_surface.m_parts[ m_source ] )
                for ( std::size_t i = 0; i < 3; ++i )
                    out.push_back( { m_surface.m_triangles[ t ][ i ], m_surface.m_triangles[ t ][ ( i + 1 ) % 3 ] } );
            return out;
        }

        [[nodiscard]] std::vector<edge> crossing_edges( const edge& uw ) const
        {
            std::vector<edge> out;
            for ( const edge& e : all_edges() )
                if ( side( uw, e.p ) > 0 && cross( uw, e ) ) out.push_back( e ); // each once
            return out;
        }

        [[nodiscard]] bool cross( const edge& x, const edge& y ) const
        {
            const auto opposite_sides = [ this ]( const edge& line, const edge& e )
            {
                const std::int64_t p = side( line, e.p ), q = side( line, e.q );
                return ( p > 0 && q < 0 ) || ( p < 0 && q > 0 );
            };
            return opposite_sides( x, y ) && opposite_sides( y, x );
        }

        // Also between different ids.
        [[nodiscard]] bool is_fixed( const edge& e ) const
        {
            const index_t t = m_surface.part_with_edge( m_source, e.p, e.q ), other = m_surface.neighbor( t, e.p, e.q );
            return m_surface.m_surface_ids[ t ] != m_surface.m_surface_ids[ other ] ||
                   m_surface.m_fixed_edges.contains( support::edge_key( e.p, e.q ) );
        }

        void fix( const edge& e ) { m_surface.m_fixed_edges.insert( support::edge_key( e.p, e.q ) ); }

        [[nodiscard]] std::optional<edge> opposite( const edge& e ) const
        {
            const index_t t = m_surface.part_with_edge( m_source, e.p, e.q );
            const index_t other = t == invalid_index ? invalid_index : m_surface.neighbor( t, e.p, e.q );
            if ( other == invalid_index ) return std::nullopt;
            return edge{ m_surface.apex( t, e.p, e.q ), m_surface.apex( other, e.p, e.q ) };
        }

        bool exchange( const edge& e )
        {
            const index_t t = m_surface.part_with_edge( m_source, e.p, e.q ), other = m_surface.neighbor( t, e.p, e.q );
            const index_t c = m_surface.apex( t, e.p, e.q ), d = m_surface.apex( other, e.p, e.q );
            const triangle& corners = m_surface.m_triangles[ t ];
            // In the order of t.
            const bool forward = corners[ ( support::place_of( corners, e.p ) + 1 ) % 3 ] == e.q;
            const index_t p = forward ? e.p : e.q, q = forward ? e.q : e.p;
            if ( side( { c, p }, d ) <= 0 || side( { d, q }, c ) <= 0 ) return false;
            m_surface.set_corners( t, { c, p, d } );
            m_surface.set_corners( other, { d, q, c } );
            return true;
        }

        index_t split_at( const edge& e, const edge& uw )
        {
            const auto p = static_cast<double>( side( uw, e.p ) ), q = static_cast<double>( side( uw, e.q ) );
            const double share = p / ( p - q );
            // Without room for a new vertex, through the nearer end.
            return m_surface.split_edge( e.p, e.q, share ).value_or( share < 0.5 ? e.p : e.q );
        }

        // The angles opposite e are together above 180 degrees.
        [[nodiscard]] bool is_better( const edge& other, const edge& e ) const
        {
            const auto& points = m_surface.m_points;
            constexpr double tolerance = 1e-9;
            return geometry::cotangent( points[ other.p ], points[ e.p ], points[ e.q ] ) +
                       geometry::cotangent( points[ other.q ], points[ e.p ], points[ e.q ] ) <
                   -tolerance;
        }

    private:
        [[nodiscard]] std::int64_t side( const edge& line, index_t v ) const
        {
            return orientation( m_surface.position_in( m_source, line.p ), m_surface.position_in( m_source, line.q ),
                                m_surface.position_in( m_source, v ) );
        }

        split_surface& m_surface;
        index_t m_source;
    };

    void split_surface::connect( index_t source, index_t u, index_t w )
    {
        part_triangulation parts( *this, source );
        // It cannot fail: the positions are exact.
        ( void )surface::connect( parts, { u, w } );
    }

    void split_surface::improve( index_t source )
    {
        part_triangulation parts( *this, source );
        surface::improve( parts, parts.all_edges() );
    }

    index_t split_surface::part_with_edge( index_t source, index_t p, index_t q ) const
    {
        for ( const index_t t : m_around[ p ] )
            if ( m_sources[ t ] == source && has( m_triangles[ t ], q ) ) return t;
        return invalid_index;
    }

    index_t split_surface::neighbor( index_t t, index_t p, index_t q ) const
    {
        for ( const index_t u : m_around[ p ] )
            if ( u != t && m_sources[ u ] == m_sources[ t ] && has( m_triangles[ u ], q ) ) return u;
        return invalid_index;
    }

    index_t split_surface::apex( index_t t, index_t p, index_t q ) const
    {
        const auto& [ a, b, c ] = m_triangles[ t ];
        return a != p && a != q ? a : b != p && b != q ? b : c;
    }

    index_t split_surface::add_vertex( const origin& o, const point3d& p )
    {
        const index_t v = index_of( m_points.size() );
        m_points.push_back( p );
        m_origins.push_back( o );
        m_around.emplace_back();
        return v;
    }

    void split_surface::add_triangle_like( index_t t, const triangle& corners )
    {
        const index_t added = index_of( m_triangles.size() );
        m_triangles.push_back( corners );
        m_sources.push_back( index_t{ m_sources[ t ] } );
        m_parts[ m_sources[ t ] ].push_back( added );
        m_surface_ids.push_back( std::int32_t{ m_surface_ids[ t ] } );
        for ( const index_t v : corners ) m_around[ v ].push_back( added );
    }

    void split_surface::set_corners( index_t t, const triangle& corners )
    {
        for ( const index_t v : m_triangles[ t ] ) std::erase( m_around[ v ], t );
        m_triangles[ t ] = corners;
        for ( const index_t v : corners ) m_around[ v ].push_back( t );
    }

    surface_mesh split_surface::mesh() const
    {
        surface_mesh out;
        out.coordinates.reserve( 3 * m_points.size() );
        for ( const point3d& p : m_points ) out.coordinates.insert( out.coordinates.end(), p.begin(), p.end() );
        out.triangles.reserve( 3 * m_triangles.size() );
        for ( const triangle& t : m_triangles ) out.triangles.insert( out.triangles.end(), t.begin(), t.end() );
        out.surface_ids = m_surface_ids;
        out.segments = split_segments();
        return out;
    }

    std::vector<index_t> split_surface::split_segments() const
    {
        if ( m_input_segments.empty() ) return {};
        std::unordered_map<std::uint64_t, std::vector<std::pair<std::int64_t, index_t>>> on_edge;
        for ( std::size_t v = 0; v < m_origins.size(); ++v )
            if ( const auto* x = std::get_if<edge_point>( &m_origins[ v ] ) )
                on_edge[ support::edge_key( x->a, x->b ) ].push_back( { x->t, static_cast<index_t>( v ) } );
        for ( auto& [ key, vertices ] : on_edge ) std::sort( vertices.begin(), vertices.end() );
        std::vector<index_t> out;
        for ( std::size_t i = 0; i + 1 < m_input_segments.size(); i += 2 )
        {
            const index_t a = m_input_segments[ i ], b = m_input_segments[ i + 1 ];
            std::vector<index_t> chain{ std::min( a, b ) };
            if ( const auto found = on_edge.find( support::edge_key( a, b ) ); found != on_edge.end() )
                for ( const auto& [ at, v ] : found->second ) chain.push_back( v );
            chain.push_back( std::max( a, b ) );
            if ( a > b ) std::reverse( chain.begin(), chain.end() );
            for ( std::size_t k = 0; k + 1 < chain.size(); ++k )
                out.insert( out.end(), { chain[ k ], chain[ k + 1 ] } );
        }
        return out;
    }
} // namespace tetramesh::surface
