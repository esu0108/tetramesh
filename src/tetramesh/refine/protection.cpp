#include "tetramesh/refine/protection.hpp"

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
#include <optional>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        constexpr double acute_angle = protection_regions::acute_angle_deg * std::numbers::pi / 180.0;
        constexpr double narrow_angle = protection_regions::narrow_angle_deg * std::numbers::pi / 180.0;

        double angle_between( const vec& a, const vec& b )
        {
            return std::acos( std::clamp( dot( a, b ) / ( length( a ) * length( b ) ), -1.0, 1.0 ) );
        }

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

        // Finds what makes the input hard to refine: acute vertices, and triangles and edges
        // with little room beside them.
        class input_shape
        {
        public:
            // inner_edges: the edges inside of a facet of several triangles. segments: the
            // given ones.
            input_shape( const working_mesh& mesh, std::span<const index_t> triangles,
                         std::unordered_set<std::uint64_t> inner_edges, std::span<const index_t> segments )
                : m_mesh( mesh ), m_triangles( triangles ), m_inner_edges( std::move( inner_edges ) ),
                  m_vertices( mesh.tr.store().input_count() )
            {
                if ( m_inner_edges.empty() )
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

            // Per input edge: the distance of the farthest opposite vertex of its
            // triangles.
            [[nodiscard]] std::unordered_map<std::uint64_t, double> widths() const;
            // The radii for the long edges of narrow triangles. New points on two of these
            // edges are as close as the triangle is narrow, and the mesh around them would
            // become as fine as that.
            [[nodiscard]] std::map<std::uint64_t, double>
            narrow_triangle_radii( const sizing::size_evaluator* size ) const;

        private:
            // Triangle t at its vertex k, with the edges ab and ac.
            struct corner
            {
                index_t a, b, c;
                vec ab, ac;
            };
            template <typename F>
            void for_each_corner( F&& f ) const
            {
                for ( std::size_t t = 0; t < m_triangles.size() / 3; ++t )
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        const index_t a = m_triangles[ 3 * t + k ], b = m_triangles[ 3 * t + ( k + 1 ) % 3 ],
                                      c = m_triangles[ 3 * t + ( k + 2 ) % 3 ];
                        f( 3 * t + k, corner{ a, b, c, edge( a, b ), edge( a, c ) } );
                    }
            }
            [[nodiscard]] vec edge( index_t a, index_t b ) const
            {
                return sub( m_mesh.position( b ), m_mesh.position( a ) );
            }
            [[nodiscard]] bool is_acute( const vec& a, const vec& b ) const
            {
                const double la = length( a ), lb = length( b );
                return la > 0 && lb > 0 && dot( a, b ) / ( la * lb ) > std::cos( acute_angle );
            }
            void add_edge( index_t a, double edge_length )
            {
                m_vertices[ a ].shortest_edge = std::min( m_vertices[ a ].shortest_edge, edge_length );
            }
            [[nodiscard]] bool is_inner( index_t a, index_t b ) const
            {
                return m_inner_edges.count( edge_key( a, b ) ) != 0;
            }
            // The width of the triangle if it is narrow and has a small angle at this corner.
            [[nodiscard]] std::optional<double> narrow_width( const corner& c,
                                                              const sizing::size_evaluator* size ) const;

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

            const working_mesh& m_mesh;
            std::span<const index_t> m_triangles;
            std::unordered_set<std::uint64_t> m_inner_edges;
            std::vector<vertex> m_vertices;
        };

        void input_shape::measure_triangles()
        {
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    add_edge( c.a, length( c.ab ) );
                    add_edge( c.a, length( c.ac ) );
                    if ( is_acute( c.ab, c.ac ) ) m_vertices[ c.a ].acute = true;
                } );
        }

        void input_shape::measure_facets()
        {
            // Joins the corners in one facet.
            support::union_find fans( m_triangles.size() );
            std::map<std::array<index_t, 2>, std::size_t> corner_at; // vertex, other end of an inner edge
            for_each_corner(
                [ & ]( std::size_t k, const corner& c )
                {
                    for ( const index_t x : { c.b, c.c } )
                    {
                        if ( !is_inner( c.a, x ) ) continue;
                        const auto [ it, fresh ] = corner_at.emplace( std::array<index_t, 2>{ c.a, x }, k );
                        if ( !fresh ) fans.unite( k, it->second );
                    }
                } );
            std::vector<double> angle( fans.size(), 0.0 );
            for_each_corner(
                [ & ]( std::size_t k, const corner& c )
                {
                    const double lb = length( c.ab ), lc = length( c.ac );
                    if ( lb > 0 && lc > 0 ) angle[ fans.find( k ) ] += angle_between( c.ab, c.ac );
                    if ( !is_inner( c.a, c.b ) ) add_edge( c.a, lb );
                    if ( !is_inner( c.a, c.c ) ) add_edge( c.a, lc );
                } );
            // A fan all around its vertex has 360 degrees.
            for ( std::size_t k = 0; k < fans.size(); ++k )
                if ( fans.find( k ) == k && angle[ k ] < acute_angle ) m_vertices[ m_triangles[ k ] ].acute = true;
        }

        void input_shape::measure_segments( std::span<const index_t> segments )
        {
            std::map<index_t, segment_end> ends;
            for ( std::size_t s = 0; s + 1 < segments.size(); s += 2 )
            {
                ends[ segments[ s ] ].segment_ends.push_back( segments[ s + 1 ] );
                ends[ segments[ s + 1 ] ].segment_ends.push_back( segments[ s ] );
            }
            for ( std::size_t k = 0; k < m_triangles.size(); ++k )
                if ( const auto it = ends.find( m_triangles[ k ] ); it != ends.end() )
                    it->second.triangles.push_back( k / 3 );
            for ( const auto& [ a, at ] : ends ) measure_segment_end( a, at );
        }

        void input_shape::measure_segment_end( index_t a, const segment_end& at )
        {
            std::vector<index_t> neighbors = at.segment_ends; // along every edge at a
            for ( const std::size_t t : at.triangles )
                for ( const index_t x : m_triangles.subspan( 3 * t, 3 ) )
                    if ( x != a ) neighbors.push_back( x );
            bool& acute = m_vertices[ a ].acute;
            for ( const index_t b : at.segment_ends )
            {
                const vec ab = edge( a, b );
                add_edge( a, length( ab ) );
                for ( const index_t c : neighbors )
                    if ( c != b && is_acute( ab, edge( a, c ) ) ) acute = true;
                for ( const std::size_t t : at.triangles )
                {
                    const auto v = m_triangles.subspan( 3 * t, 3 );
                    const vec normal = cross( edge( v[ 0 ], v[ 1 ] ), edge( v[ 0 ], v[ 2 ] ) );
                    // The angle with the plane is below the limit iff its sine is.
                    const double l = length( normal ) * length( ab );
                    if ( l > 0 && std::abs( dot( ab, normal ) ) / l < std::sin( acute_angle ) ) acute = true;
                }
            }
            if ( acute )
                for ( const index_t c : neighbors ) add_edge( a, length( edge( a, c ) ) );
        }

        std::unordered_map<std::uint64_t, double> input_shape::widths() const
        {
            std::unordered_map<std::uint64_t, double> width;
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    const double l = length( c.ab );
                    double& w = width[ edge_key( c.a, c.b ) ];
                    if ( l > 0 ) w = std::max( w, length( cross( c.ab, c.ac ) ) / l );
                } );
            return width;
        }

        std::optional<double> input_shape::narrow_width( const corner& c, const sizing::size_evaluator* size ) const
        {
            if ( !( angle_between( c.ab, c.ac ) < narrow_angle ) ) return std::nullopt;
            // Inside of a larger facet there is more room.
            if ( is_inner( c.a, c.b ) || is_inner( c.a, c.c ) || is_inner( c.b, c.c ) ) return std::nullopt;
            const double longest = std::max( { length( c.ab ), length( c.ac ), length( edge( c.b, c.c ) ) } );
            const double width = length( cross( c.ab, c.ac ) ) / longest;
            if ( size == nullptr ) return width;
            const vec centroid = add( m_mesh.position( c.a ), scale( add( c.ab, c.ac ), 1.0 / 3 ) );
            const std::int32_t region = m_mesh.region[ m_mesh.tr.incident_tetrahedron( c.a ) ];
            if ( width > protection_regions::narrow_width_ratio * size->graded( centroid, region ) )
                return std::nullopt;
            return width;
        }

        std::map<std::uint64_t, double> input_shape::narrow_triangle_radii( const sizing::size_evaluator* size ) const
        {
            std::map<std::uint64_t, double> radii;
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    const std::optional<double> width = narrow_width( c, size );
                    if ( !width ) return;
                    for ( const index_t end : { c.b, c.c } )
                    {
                        double& radius = radii[ edge_key( c.a, end ) ];
                        radius = std::max( radius, protection_regions::narrow_radius_ratio * *width );
                    }
                } );
            return radii;
        }

        // The smallest wedge along each input segment.
        std::map<std::uint64_t, double> meshed_wedges( const working_mesh& mesh, unsigned threads )
        {
            struct wedge
            {
                std::uint64_t edge;
                std::uint64_t segment;
                double angle;
            };
            std::vector<wedge> parts;
            parts.reserve( mesh.edges.size() );
            for ( const auto& [ k, segment ] : mesh.edges )
                parts.push_back( { k, edge_key( segment[ 0 ], segment[ 1 ] ), 0 } );
            support::parallel_for( parts.size(), 1024, threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( wedge& w : std::span( parts ).subspan( begin, end - begin ) )
                                       {
                                           const auto [ u, v ] = edge_vertices( w.edge );
                                           w.angle = smallest_meshed_wedge( mesh, u, v );
                                       }
                                   } );
            std::map<std::uint64_t, double> wedges;
            for ( const wedge& w : parts )
            {
                if ( w.angle <= 0 ) continue;
                const auto [ it, fresh ] = wedges.emplace( w.segment, w.angle );
                if ( !fresh ) it->second = std::min( it->second, w.angle );
            }
            return wedges;
        }
    } // namespace

    protection_regions protection_regions::build( const working_mesh& mesh, std::span<const index_t> triangles,
                                                  std::span<const index_t> facets, std::span<const index_t> segments,
                                                  const sizing::size_evaluator* size, unsigned threads )
    {
        std::unordered_set<std::uint64_t> inner_edges;
        if ( !facets.empty() ) inner_edges = tetramesh::surface::inner_edges( triangles, facets );
        const input_shape input( mesh, triangles, std::move( inner_edges ), segments );

        protection_regions out;
        std::vector<capsule_set::capsule> regions;
        for ( index_t v = 0; v < input.vertices().size(); ++v )
        {
            const auto& [ acute, shortest_edge ] = input.vertices()[ v ];
            if ( !acute || !std::isfinite( shortest_edge ) ) continue;
            regions.push_back( { mesh.position( v ), mesh.position( v ), shortest_edge } );
            out.m_vertex_ids.push_back( v );
            out.m_vertex_radii.push_back( shortest_edge );
        }

        // Ordered, because it gives the order of the output.
        std::map<std::uint64_t, double> radii = input.narrow_triangle_radii( size );
        const std::unordered_map<std::uint64_t, double> widths = input.widths();
        for ( const auto& [ key, angle ] : meshed_wedges( mesh, threads ) )
        {
            if ( !( angle * 180.0 / std::numbers::pi < acute_dihedral_deg ) ) continue;
            const auto width = widths.find( key );
            if ( width == widths.end() || !( width->second > 0 ) ) continue;
            double& radius = radii[ key ];
            radius = std::max( radius, width->second );
        }
        for ( const auto& [ key, radius ] : radii )
        {
            const auto [ a, b ] = edge_vertices( key );
            regions.push_back( { mesh.position( a ), mesh.position( b ), radius } );
            out.m_segment_ids.insert( out.m_segment_ids.end(), { a, b } );
            out.m_segment_radii.push_back( radius );
        }
        out.m_regions = capsule_set( std::move( regions ) );
        return out;
    }
} // namespace tetramesh::refine
