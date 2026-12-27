#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/delaunay/ghost_pairs.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <new>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    namespace
    {
        // A face by its sorted vertices, and where it is (encoded).
        struct face_at
        {
            support::triple key;
            index_t face;
            auto operator<=>( const face_at& ) const = default;
        };
    } // namespace

    void triangulation::link( index_t a, index_t b )
    {
        m_tets[ tet_of( a ) ].adj[ face_of( a ) ] = b;
        m_tets[ tet_of( b ) ].adj[ face_of( b ) ] = a;
    }

    result<std::vector<index_t>> triangulation::add_tetrahedra( std::span<const std::array<index_t, 4>> tets )
    {
        std::vector<face_at> faces;
        faces.reserve( 4 * tets.size() );
        for ( const auto& v : tets )
        {
            const auto t = static_cast<index_t>( m_tets.size() );
            for ( index_t x : v )
                if ( x >= m_store.size() )
                    return error{ error_code::invalid_input, "from_tetrahedra: vertex id out of range" };
            if ( geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != sign::positive )
                return error{ error_code::invalid_input,
                              "from_tetrahedra: tetrahedron " + std::to_string( t ) + " is not positively oriented" };
            m_tets.push_back( { v, { invalid_index, invalid_index, invalid_index, invalid_index } } );
            for ( std::size_t i = 0; i < 4; ++i )
                faces.push_back( { support::sorted( support::inward_face( v, i ) ), encode( t, i ) } );
            for ( index_t x : v ) m_star_seeds.set( x, t );
        }
        std::sort( faces.begin(), faces.end() );
        std::vector<index_t> boundary;
        for ( std::size_t i = 0; i < faces.size(); )
        {
            std::size_t end = i + 1;
            while ( end < faces.size() && faces[ end ].key == faces[ i ].key ) ++end;
            if ( end - i > 2 ) return error{ error_code::invalid_input, "from_tetrahedra: a face of three tetrahedra" };
            if ( end - i == 2 )
                link( faces[ i ].face, faces[ i + 1 ].face );
            else
                boundary.push_back( faces[ i ].face );
            i = end;
        }
        return boundary;
    }

    result<void> triangulation::close_boundary( std::span<const index_t> boundary )
    {
        const auto ghosts = add_ghosts( boundary );
        if ( !ghosts ) return ghosts.error();
        find_other_star_parts( *ghosts );
        return {};
    }

    result<std::vector<index_t>> triangulation::add_ghosts( std::span<const index_t> boundary )
    {
        std::vector<index_t> ghosts;
        ghosts.reserve( boundary.size() );
        std::vector<face_at> faces; // those with the infinite vertex
        faces.reserve( 3 * boundary.size() );
        for ( const index_t face : boundary )
        {
            // Two vertices are swapped to keep the orientation of ghosts.
            const std::size_t i = face_of( face );
            const index_t ghost = allocate();
            tetrahedron g{ m_tets[ tet_of( face ) ].v, { invalid_index, invalid_index, invalid_index, invalid_index } };
            g.v[ i ] = infinite_vertex;
            std::swap( g.v[ ( i + 1 ) % 4 ], g.v[ ( i + 2 ) % 4 ] );
            m_tets[ ghost ] = g;
            ghosts.push_back( ghost );
            link( face, encode( ghost, i ) );
            for ( std::size_t k = 0; k < 4; ++k )
                if ( k != i )
                    faces.push_back( { support::sorted( support::inward_face( g.v, k ) ), encode( ghost, k ) } );
        }
        std::sort( faces.begin(), faces.end() );
        std::vector<ghost_at_edge> around;
        for ( std::size_t i = 0; i < faces.size(); )
        {
            const support::triple& key = faces[ i ].key;
            around.clear();
            for ( ; i < faces.size() && faces[ i ].key == key; ++i )
            {
                const index_t face = faces[ i ].face;
                around.push_back( ghost_seen_from_edge( m_tets[ tet_of( face ) ].v, face_of( face ), face ) );
            }
            if ( !pair_across_gaps( m_store, key[ 0 ], key[ 1 ], around ) )
                return error{ error_code::invalid_input, "the boundary of the tetrahedra is not closed at an edge" };
            for ( std::size_t k = 0; k < around.size(); k += 2 ) link( around[ k ].id, around[ k + 1 ].id );
        }
        return ghosts;
    }

    result<void> triangulation::keep_tetrahedra( tet_predicate kept )
    {
        std::vector<char> stays( m_tets.size(), 0 );
        for ( index_t t = 0; t < m_tets.size(); ++t ) stays[ t ] = alive( t ) && !is_ghost( t ) && kept( t ) ? 1 : 0;
        m_star_seeds.clear( m_store.size() );
        std::vector<index_t> boundary;
        for ( index_t t = 0; t < m_tets.size(); ++t )
        {
            if ( !stays[ t ] ) continue;
            m_hint = t;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                m_star_seeds.set( m_tets[ t ].v[ i ], t );
                if ( !stays[ m_tets[ t ].neighbor( i ) ] ) boundary.push_back( encode( t, i ) );
            }
        }
        for ( index_t t = 0; t < stays.size(); ++t )
            if ( !stays[ t ] && alive( t ) ) release( t );
        return close_boundary( boundary );
    }

    void triangulation::initialize( index_t a, index_t b, index_t c, index_t d )
    {
        if ( geometry::orient3d( m_store, a, b, c, d ) == sign::negative ) std::swap( b, c );
        m_tets.assign( 1, { { a, b, c, d }, {} } );
        const std::array<index_t, 4> faces{ encode( 0, 0 ), encode( 0, 1 ), encode( 0, 2 ), encode( 0, 3 ) };
        for ( index_t v : { a, b, c, d } ) m_star_seeds.set( v, 0 );
        const result<void> closed = close_boundary( faces );
        assert( closed );
        ( void )closed;
        m_mark.assign( m_tets.size(), 0 );
        m_hint = 0;
    }

    std::vector<std::array<index_t, 4>> triangulation::finite_tetrahedra() const
    {
        std::vector<std::array<index_t, 4>> out;
        for ( index_t t = 0; t < m_tets.size(); ++t )
        {
            if ( alive( t ) && !is_ghost( t ) ) out.push_back( m_tets[ t ].v );
        }
        return out;
    }

    result<index_t> triangulation::insert_steiner( index_t a, index_t b, double t )
    {
        const std::size_t n = m_store.input_count();
        if ( a >= n || b >= n )
            return error{ error_code::invalid_input, "Steiner point endpoints must be input points" };
        try
        {
            const index_t v = m_store.add_implicit( a, b, t );
            if ( v == invalid_index )
            {
                return error{ error_code::invalid_input,
                              "invalid Steiner point (coincident endpoints, parameter or index range)" };
            }
            if ( v >= infinite_vertex )
                return error{ error_code::unsupported_geometry, "too many vertices for 32-bit indices" };
            m_vertex_of_point.push_back( invalid_index );
            m_star_seeds.resize( m_store.size() );
            index_t near = t <= 0.5 ? incident_tetrahedron( m_vertex_of_point[ a ] )
                                    : incident_tetrahedron( m_vertex_of_point[ b ] );
            if ( near != invalid_index && is_ghost( near ) )
            {
                // Start at a finite tetrahedron.
                const tetrahedron& g = m_tets[ near ];
                for ( std::size_t i = 0; i < 4; ++i )
                    if ( g.v[ i ] == infinite_vertex ) near = g.neighbor( i );
            }
            if ( near != invalid_index ) m_hint = near;
            insert( v );
            return m_vertex_of_point[ v ];
        }
        catch ( const std::bad_alloc& )
        {
            return error{ error_code::out_of_memory, "out of memory while inserting a Steiner point" };
        }
        catch ( const capacity_exceeded& )
        {
            return error{ error_code::unsupported_geometry, "tetrahedron count exceeds the 32-bit index range" };
        }
        catch ( const contradicting_signs& )
        {
            return error{ error_code::internal_error, "uncertain signs contradict each other" };
        }
    }

    result<triangulation> triangulation::from_tetrahedra( geometry::point_store store,
                                                          std::span<const std::array<index_t, 4>> tets )
    {
        try
        {
            const std::size_t n = store.size();
            if ( 5 * tets.size() + 16 >= max_tetrahedra )
                return error{ error_code::unsupported_geometry, "tetrahedron count exceeds the 32-bit index range" };
            triangulation tr;
            tr.m_store = std::move( store );
            tr.m_vertex_of_point.resize( n );
            for ( std::size_t v = 0; v < n; ++v ) tr.m_vertex_of_point[ v ] = static_cast<index_t>( v );
            tr.m_star_seeds.clear( n );
            tr.m_tets.reserve( tets.size() * 5 / 4 + 16 );
            const auto boundary = tr.add_tetrahedra( tets );
            if ( !boundary ) return boundary.error();
            if ( auto r = tr.close_boundary( *boundary ); !r ) return r.error();
            tr.m_mark.assign( tr.m_tets.size(), 0 );
            tr.m_stats.input_points = n;
            tr.m_stats.inserted_points = n;
            return tr;
        }
        catch ( const std::bad_alloc& )
        {
            return error{ error_code::out_of_memory, "out of memory building the triangulation" };
        }
    }

    namespace
    {
        result<void> check_points( std::span<const point3d> points )
        {
            if ( !checked_index( points.size() ) || points.size() >= infinite_vertex )
                return error{ error_code::unsupported_geometry, "too many points for 32-bit indices" };
            for ( std::size_t i = 0; i < points.size(); ++i )
            {
                if ( !geometry::is_finite( points[ i ] ) )
                    return error{ error_code::invalid_input,
                                  "point " + std::to_string( i ) + " has a non-finite coordinate" };
                if ( !geometry::in_guaranteed_range( points[ i ] ) )
                    return error{ error_code::numerical_failure,
                                  "point " + std::to_string( i ) + " is outside the guaranteed coordinate range" };
            }
            return {};
        }

        bool is_permutation( std::span<const index_t> order, std::size_t n )
        {
            std::vector<char> seen( n, 0 );
            for ( index_t i : order )
            {
                if ( i >= n || seen[ i ] ) return false;
                seen[ i ] = 1;
            }
            return order.size() == n;
        }

        // The point farthest from the line through a and b.
        index_t farthest_from_line( const geometry::point_store& s, index_t a, index_t b )
        {
            const point3d& origin = s.approx( a );
            const point3d line = geometry::sub( s.approx( b ), origin );
            index_t farthest = a;
            double largest = 0;
            for ( index_t v = 0; v < s.size(); ++v )
            {
                const double distance =
                    geometry::length( geometry::cross( line, geometry::sub( s.approx( v ), origin ) ) );
                if ( distance > largest )
                {
                    largest = distance;
                    farthest = v;
                }
            }
            return farthest;
        }

        // Empty if there are none.
        std::vector<index_t> independent_points( const geometry::point_store& s, std::span<const index_t> order )
        {
            std::vector<index_t> v;
            for ( index_t i : order )
            {
                const bool independent =
                    v.empty() || ( v.size() == 1 && !geometry::same_point( s, i, v[ 0 ] ) ) ||
                    ( v.size() == 2 && geometry::projection_axis( s, v[ 0 ], v[ 1 ], i ) >= 0 ) ||
                    ( v.size() == 3 && geometry::orient3d( s, v[ 0 ], v[ 1 ], v[ 2 ], i ) != sign::zero );
                if ( independent ) v.push_back( i );
                // Within a tolerance, nearly collinear points are coplanar with every other one.
                if ( v.size() == 3 && s.has_planes() ) v[ 2 ] = farthest_from_line( s, v[ 0 ], v[ 1 ] );
                if ( v.size() == 4 ) return v;
            }
            return {};
        }
    } // namespace

    result<triangulation> triangulation::build( std::span<const point3d> points, const delaunay_options& options )
    {
        if ( auto r = check_points( points ); !r ) return r.error();
        const std::size_t n = points.size();
        try
        {
            if ( !options.insertion_order.empty() && !is_permutation( options.insertion_order, n ) )
                return error{ error_code::invalid_input, "insertion_order is not a permutation of the points" };
            const std::vector<index_t> order = options.insertion_order.empty()
                                                   ? spatial::brio_order( points, options.seed, options.threads )
                                                   : options.insertion_order;
            triangulation tr;
            tr.m_store = geometry::point_store( points, options.planes );
            tr.m_vertex_of_point.assign( n, invalid_index );
            tr.m_star_seeds.clear( n );
            tr.m_rng = options.seed;
            tr.m_stats.input_points = n;
            const std::vector<index_t> first = independent_points( tr.m_store, order );
            if ( first.empty() )
                return error{ error_code::unsupported_geometry,
                              "fewer than four affinely independent points (all points are coplanar, collinear or "
                              "coincident)" };
            tr.initialize( first[ 0 ], first[ 1 ], first[ 2 ], first[ 3 ] );
            for ( index_t v : first ) tr.m_vertex_of_point[ v ] = v;
            tr.m_stats.inserted_points = 4;
            options.progress.expect( n );
            for ( index_t i : order )
            {
                options.progress.advance();
                if ( std::find( first.begin(), first.end(), i ) == first.end() ) tr.insert( i );
            }
            return tr;
        }
        catch ( const std::bad_alloc& )
        {
            return error{ error_code::out_of_memory, "out of memory during Delaunay tetrahedralization" };
        }
        catch ( const capacity_exceeded& )
        {
            return error{ error_code::unsupported_geometry, "tetrahedron count exceeds the 32-bit index range" };
        }
        catch ( const contradicting_signs& )
        {
            return error{ error_code::internal_error, "uncertain signs contradict each other" };
        }
    }
} // namespace tetramesh::delaunay
