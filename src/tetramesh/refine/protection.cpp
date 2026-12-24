#include "tetramesh/refine/protection.hpp"

#include "tetramesh/refine/input_triangles.hpp"
#include "tetramesh/refine/narrow_triangles.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/support/union_find.hpp"
#include "tetramesh/surface/coplanar.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <span>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        constexpr double acute_angle = protection_regions::acute_angle_deg * std::numbers::pi / 180.0;

        // The smallest angle at uv between two constraint faces with only meshed
        // tetrahedra between them, in radians. 0 if there is none.
        double smallest_meshed_wedge( const working_mesh& mesh, index_t u, index_t v )
        {
            std::vector<index_t> ring;
            mesh.finite_edge_star( u, v, ring );
            support::union_find wedges( ring.size() );
            for ( std::size_t i = 0; i < ring.size(); ++i )
            {
                const auto& tet = mesh.tr.tet( ring[ i ] );
                for ( std::size_t k = 0; k < 4; ++k )
                {
                    const index_t opposite = tet.v[ k ];
                    if ( opposite == u || opposite == v ) continue;
                    const index_t neighbor = tet.neighbor( k );
                    const auto j = std::find( ring.begin(), ring.end(), neighbor );
                    if ( j != ring.end() && !mesh.faces.count( support::sorted( support::inward_face( tet.v, k ) ) ) )
                        wedges.unite( i, static_cast<std::size_t>( j - ring.begin() ) );
                }
            }
            std::vector<double> angle( ring.size(), 0.0 );
            const vec origin = mesh.position( u );
            const vec e = sub( mesh.position( v ), origin );
            const auto across_edge = [ & ]( index_t x )
            {
                const vec d = sub( mesh.position( x ), origin );
                return sub( d, scale( e, dot( d, e ) / dot( e, e ) ) );
            };
            for ( std::size_t i = 0; i < ring.size(); ++i )
            {
                double& sum = angle[ wedges.find( i ) ];
                if ( !mesh.meshed[ ring[ i ] ] ) sum = -infinity;
                const auto [ c, d ] = opposite_edge( mesh.tr.tet( ring[ i ] ).v, u, v );
                const vec a = across_edge( c ), b = across_edge( d );
                if ( length( a ) > 0 && length( b ) > 0 ) sum += angle_between( a, b );
            }
            double smallest = infinity;
            for ( const double a : angle )
                if ( a > 0 ) smallest = std::min( smallest, a );
            return std::isfinite( smallest ) ? smallest : 0;
        }

        // Finds the input vertices with an acute angle between edges, facets or segments.
        class acute_vertices
        {
        public:
            // segments: the given ones.
            acute_vertices( const input_triangles& input, std::span<const index_t> segments, std::size_t vertex_count )
                : m_input( input ), m_vertices( vertex_count )
            {
                if ( !m_input.has_inner_edges() )
                    measure_triangles();
                else
                    measure_facets();
                measure_segments( segments );
            }

            struct vertex
            {
                bool acute = false;
                double shortest_edge = infinity; // of the input edges at it
            };
            [[nodiscard]] const std::vector<vertex>& vertices() const { return m_vertices; }

        private:
            [[nodiscard]] bool is_acute( const vec& a, const vec& b ) const
            {
                const double la = length( a ), lb = length( b );
                return la > 0 && lb > 0 && dot( a, b ) / ( la * lb ) > std::cos( acute_angle );
            }
            void add_edge( index_t a, double edge_length )
            {
                m_vertices[ a ].shortest_edge = std::min( m_vertices[ a ].shortest_edge, edge_length );
            }
            // Each triangle is a facet.
            void measure_triangles();
            // The angle of a facet at a vertex is the sum of those of its triangles.
            void measure_facets();
            // The angles of the given segments with each other, with edges and with
            // triangles.
            void measure_segments( std::span<const index_t> segments );
            // What meets at an end of given segments.
            struct segment_end
            {
                std::vector<index_t> segment_ends; // the other ends of the segments
                std::vector<std::size_t> triangles;
            };
            void measure_segment_end( index_t a, const segment_end& at );

            const input_triangles& m_input;
            std::vector<vertex> m_vertices;
        };

        void acute_vertices::measure_triangles()
        {
            m_input.for_each_corner(
                [ & ]( std::size_t, const input_triangles::corner& c )
                {
                    add_edge( c.a, length( c.ab ) );
                    add_edge( c.a, length( c.ac ) );
                    if ( is_acute( c.ab, c.ac ) ) m_vertices[ c.a ].acute = true;
                } );
        }

        void acute_vertices::measure_facets()
        {
            // Joins the corners in one facet.
            support::union_find fans( m_input.vertices().size() );
            std::map<std::array<index_t, 2>, std::size_t> corner_at; // vertex, other end of an inner edge
            m_input.for_each_corner(
                [ & ]( std::size_t k, const input_triangles::corner& c )
                {
                    for ( const index_t x : { c.b, c.c } )
                    {
                        if ( !m_input.is_inner( c.a, x ) ) continue;
                        const auto [ it, fresh ] = corner_at.emplace( std::array<index_t, 2>{ c.a, x }, k );
                        if ( !fresh ) fans.unite( k, it->second );
                    }
                } );
            std::vector<double> angle( fans.size(), 0.0 );
            m_input.for_each_corner(
                [ & ]( std::size_t k, const input_triangles::corner& c )
                {
                    const double lb = length( c.ab ), lc = length( c.ac );
                    if ( lb > 0 && lc > 0 ) angle[ fans.find( k ) ] += angle_between( c.ab, c.ac );
                    if ( !m_input.is_inner( c.a, c.b ) ) add_edge( c.a, lb );
                    if ( !m_input.is_inner( c.a, c.c ) ) add_edge( c.a, lc );
                } );
            // A fan all around its vertex has 360 degrees.
            for ( std::size_t k = 0; k < fans.size(); ++k )
                if ( fans.find( k ) == k && angle[ k ] < acute_angle )
                    m_vertices[ m_input.vertices()[ k ] ].acute = true;
        }

        void acute_vertices::measure_segments( std::span<const index_t> segments )
        {
            std::map<index_t, segment_end> ends;
            for ( std::size_t s = 0; s + 1 < segments.size(); s += 2 )
            {
                ends[ segments[ s ] ].segment_ends.push_back( segments[ s + 1 ] );
                ends[ segments[ s + 1 ] ].segment_ends.push_back( segments[ s ] );
            }
            for ( std::size_t k = 0; k < m_input.vertices().size(); ++k )
                if ( const auto it = ends.find( m_input.vertices()[ k ] ); it != ends.end() )
                    it->second.triangles.push_back( k / 3 );
            for ( const auto& [ a, at ] : ends ) measure_segment_end( a, at );
        }

        void acute_vertices::measure_segment_end( index_t a, const segment_end& at )
        {
            std::vector<index_t> neighbors = at.segment_ends; // along every edge at a
            for ( const std::size_t t : at.triangles )
                for ( const index_t x : m_input.vertices().subspan( 3 * t, 3 ) )
                    if ( x != a ) neighbors.push_back( x );
            bool& acute = m_vertices[ a ].acute;
            for ( const index_t b : at.segment_ends )
            {
                const vec ab = m_input.edge( a, b );
                add_edge( a, length( ab ) );
                for ( const index_t c : neighbors )
                    if ( c != b && is_acute( ab, m_input.edge( a, c ) ) ) acute = true;
                for ( const std::size_t t : at.triangles )
                {
                    const auto v = m_input.vertices().subspan( 3 * t, 3 );
                    const vec normal = cross( m_input.edge( v[ 0 ], v[ 1 ] ), m_input.edge( v[ 0 ], v[ 2 ] ) );
                    // The angle with the plane is below the limit iff its sine is.
                    const double l = length( normal ) * length( ab );
                    if ( l > 0 && std::abs( dot( ab, normal ) ) / l < std::sin( acute_angle ) ) acute = true;
                }
            }
            if ( acute )
                for ( const index_t c : neighbors ) add_edge( a, length( m_input.edge( a, c ) ) );
        }

        // The input segments with a narrow wedge somewhere along them (sorted edge keys).
        std::vector<std::uint64_t> narrow_wedges( const working_mesh& mesh, unsigned threads )
        {
            constexpr double narrow = protection_regions::acute_dihedral_deg;
            std::vector<std::pair<std::uint64_t, input_segment>> edges;
            edges.reserve( mesh.edges.size() );
            for ( const auto& e : mesh.edges ) edges.push_back( e );
            const auto parts = support::map_chunks<std::vector<std::uint64_t>>(
                edges.size(), 1024, threads,
                [ & ]( std::size_t begin, std::size_t end )
                {
                    std::vector<std::uint64_t> part;
                    for ( const auto& [ edge, segment ] : std::span( edges ).subspan( begin, end - begin ) )
                    {
                        const auto [ u, v ] = edge_vertices( edge );
                        const double angle = smallest_meshed_wedge( mesh, u, v );
                        if ( angle > 0 && angle * 180.0 / std::numbers::pi < narrow )
                            part.push_back( edge_key( segment[ 0 ], segment[ 1 ] ) );
                    }
                    return part;
                } );
            std::vector<std::uint64_t> segments;
            for ( const auto& part : parts ) segments.insert( segments.end(), part.begin(), part.end() );
            std::sort( segments.begin(), segments.end() );
            segments.erase( std::unique( segments.begin(), segments.end() ), segments.end() );
            return segments;
        }

        // The radii around input edges: those of narrow triangles and of narrow wedges. Each edge
        // once, with the largest one, in the order of the output.
        std::vector<edge_radius> radii_around_edges( const input_triangles& input, const working_mesh& mesh,
                                                     const sizing::size_evaluator* size, unsigned threads )
        {
            std::vector<edge_radius> radii = narrow_triangle_radii( input, mesh, size, threads );
            const std::vector<std::uint64_t> narrow = narrow_wedges( mesh, threads );
            const std::vector<double> widths = input.widths( narrow );
            for ( std::size_t k = 0; k < narrow.size(); ++k )
                if ( widths[ k ] > 0 ) radii.push_back( { narrow[ k ], widths[ k ] } );
            support::parallel_sort(
                radii,
                []( const edge_radius& a, const edge_radius& b )
                {
                    return a.edge != b.edge ? a.edge < b.edge : a.radius > b.radius;
                },
                threads );
            const auto repeated = std::ranges::unique( radii, {}, &edge_radius::edge );
            radii.erase( repeated.begin(), repeated.end() );
            return radii;
        }
    } // namespace

    protection_regions protection_regions::build( const working_mesh& mesh, std::span<const index_t> triangles,
                                                  std::span<const index_t> facets, std::span<const index_t> segments,
                                                  const sizing::size_evaluator* size, unsigned threads )
    {
        std::unordered_set<std::uint64_t> inner_edges;
        if ( !facets.empty() ) inner_edges = tetramesh::surface::inner_edges( triangles, facets );
        const input_triangles input( mesh, triangles, std::move( inner_edges ) );
        const acute_vertices corners( input, segments, mesh.tr.store().input_count() );

        protection_regions out;
        std::vector<capsule_set::capsule> regions;
        for ( index_t v = 0; v < corners.vertices().size(); ++v )
        {
            const auto& [ acute, shortest_edge ] = corners.vertices()[ v ];
            if ( !acute || !std::isfinite( shortest_edge ) ) continue;
            regions.push_back( { mesh.position( v ), mesh.position( v ), shortest_edge } );
            out.m_vertex_ids.push_back( v );
            out.m_vertex_radii.push_back( shortest_edge );
        }

        for ( const auto& [ edge, radius ] : radii_around_edges( input, mesh, size, threads ) )
        {
            const auto [ a, b ] = edge_vertices( edge );
            regions.push_back( { mesh.position( a ), mesh.position( b ), radius } );
            out.m_segment_ids.insert( out.m_segment_ids.end(), { a, b } );
            out.m_segment_radii.push_back( radius );
        }
        out.m_regions = capsule_set( std::move( regions ), threads );
        return out;
    }

    void vertex_protection::look_up_all( unsigned threads )
    {
        const geometry::point_store& store = m_mesh->tr.store();
        m_radii.assign( store.size(), unknown );
        support::parallel_for( store.size(), 1024, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                                       if ( store.kind( v ) != geometry::point_kind::unused )
                                           m_radii[ v ] = m_regions->largest_radius( m_mesh->position( v ) );
                               } );
    }
} // namespace tetramesh::refine
