#include "tetramesh/meshed_surface.hpp"

#include "tetramesh/surface/coplanar.hpp"

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <unordered_set>
#include <utility>

namespace tetramesh::detail
{
    using editing::edge_key;

    meshed_surface::meshed_surface( const surface_mesh_view& input, const geometry::point_store& points, bool merge,
                                    double merge_distance )
        : m_input( input )
    {
        if ( merge )
        {
            auto merged = surface::retriangulate_coplanar( points, input.triangles, input.surface_ids, input.segments );
            m_triangles = std::move( merged.triangles );
            m_triangle_groups = std::move( merged.triangle_groups );
            m_input_groups = std::move( merged.input_groups );
            if ( points.has_planes() ) m_merge_distance = merge_distance;
            name_facets();
        }
        number_given_segments();
    }

    meshed_surface::meshed_surface( const surface_mesh_view& input, const tet_mesh& mesh ) : m_input( input )
    {
        if ( !mesh.surface_triangles.empty() )
        {
            m_triangles = mesh.surface_triangles;
            m_triangle_groups = mesh.surface_triangle_groups;
            m_input_groups = mesh.input_triangle_groups;
            m_merge_distance = mesh.coplanar_tolerance;
            name_facets();
        }
        number_given_segments();
    }

    void meshed_surface::name_facets()
    {
        m_triangle_facets = surface::first_triangles( m_triangle_groups );
        m_surface_ids = surface::group_surface_ids( m_triangle_groups, m_input_groups, m_input.surface_ids );
    }

    void meshed_surface::number_given_segments()
    {
        for ( std::size_t s = 0; 2 * s + 1 < m_input.segments.size(); ++s )
            m_given_segments.emplace( edge_key( m_input.segments[ 2 * s ], m_input.segments[ 2 * s + 1 ] ),
                                      static_cast<index_t>( s ) );
    }

    std::optional<index_t> meshed_surface::given_segment( const editing::input_segment& segment ) const
    {
        const auto it = m_given_segments.find( edge_key( segment[ 0 ], segment[ 1 ] ) );
        if ( it == m_given_segments.end() ) return std::nullopt;
        return it->second;
    }

    std::vector<constrained::segment> meshed_surface::constraint_segments() const
    {
        std::vector<constrained::segment> segments = constrained::segments_of_triangles( triangles() );
        std::unordered_set<std::uint64_t> inside;
        if ( is_merged() ) inside = surface::inner_edges( m_triangles, m_triangle_facets );
        std::unordered_set<std::uint64_t> listed;
        std::erase_if( segments,
                       [ & ]( const constrained::segment& s )
                       {
                           const std::uint64_t key = edge_key( s.a, s.b );
                           if ( inside.count( key ) != 0 && m_given_segments.count( key ) == 0 ) return true;
                           listed.insert( key );
                           return false;
                       } );
        for ( std::size_t s = 0; 2 * s + 1 < m_input.segments.size(); ++s )
        {
            const auto [ a, b ] = std::minmax( m_input.segments[ 2 * s ], m_input.segments[ 2 * s + 1 ] );
            if ( listed.insert( edge_key( a, b ) ).second ) segments.push_back( { a, b } );
        }
        return segments;
    }

    void meshed_surface::store( tet_mesh& mesh, const editing::edge_map& constraint_edges )
    {
        store_segment_edges( mesh, constraint_edges );
        mesh.surface_triangles = std::move( m_triangles );
        mesh.surface_triangle_groups = std::move( m_triangle_groups );
        mesh.input_triangle_groups = std::move( m_input_groups );
        mesh.coplanar_tolerance = m_merge_distance;
    }

    void meshed_surface::store_segment_edges( tet_mesh& mesh, const editing::edge_map& constraint_edges ) const
    {
        if ( m_given_segments.empty() ) return;
        // The parameter of x on the segment.
        const auto position = [ & ]( index_t x, const editing::input_segment& segment )
        {
            if ( x == segment[ 0 ] ) return 0.0;
            if ( x == segment[ 1 ] ) return 1.0;
            const steiner_point& p = mesh.steiner_points[ x - mesh.input_vertex_count ];
            return p.a == segment[ 0 ] ? p.t : 1.0 - p.t;
        };
        std::vector<std::tuple<index_t, double, index_t, index_t>> edges; // In the direction of the segment.
        for ( const auto& [ k, segment ] : constraint_edges )
        {
            const std::optional<index_t> given = given_segment( segment );
            if ( !given ) continue;
            auto [ u, v ] = editing::edge_vertices( k );
            double pu = position( u, segment ), pv = position( v, segment );
            if ( pv < pu )
            {
                std::swap( u, v );
                std::swap( pu, pv );
            }
            edges.emplace_back( *given, pu, u, v );
        }
        std::sort( edges.begin(), edges.end() );
        for ( const auto& [ s, p, u, v ] : edges )
        {
            mesh.segment_edges.insert( mesh.segment_edges.end(), { u, v } );
            mesh.segment_edge_sources.push_back( s );
        }
    }
} // namespace tetramesh::detail
