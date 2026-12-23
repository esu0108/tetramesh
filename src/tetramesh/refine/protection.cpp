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
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        constexpr double acute_angle = protection_regions::acute_angle_deg * std::numbers::pi / 180.0;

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

        // Finds the acute input vertices.
        class input_angles
        {
        public:
            input_angles( const working_mesh& mesh, std::span<const index_t> triangles )
                : m_mesh( mesh ), m_triangles( triangles ), m_vertices( mesh.tr.store().input_count() )
            {
            }

            struct vertex
            {
                bool acute = false;
                double shortest_edge = infinity; // of the input edges at it
            };
            [[nodiscard]] const std::vector<vertex>& vertices() const { return m_vertices; }

            // Each triangle is a facet.
            void measure_triangles();
            // Facets of several triangles: the angle of a facet at a vertex is the sum of
            // those of its triangles.
            void measure_facets( const std::unordered_set<std::uint64_t>& inner_edges );
            // The angles of the given segments with each other, with edges and with
            // triangles.
            void measure_segments( std::span<const index_t> segments );
            // Per input edge: the distance of the farthest opposite vertex of its
            // triangles.
            [[nodiscard]] std::unordered_map<std::uint64_t, double> widths() const;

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
            // What meets at an end of given segments.
            struct segment_end
            {
                std::vector<index_t> segment_ends; // the other ends of the segments
                std::vector<std::size_t> triangles;
            };
            void measure_segment_end( index_t a, const segment_end& at );

            const working_mesh& m_mesh;
            std::span<const index_t> m_triangles;
            std::vector<vertex> m_vertices;
        };

        void input_angles::measure_triangles()
        {
            for_each_corner(
                [ & ]( std::size_t, const corner& c )
                {
                    add_edge( c.a, length( c.ab ) );
                    add_edge( c.a, length( c.ac ) );
                    if ( is_acute( c.ab, c.ac ) ) m_vertices[ c.a ].acute = true;
                } );
        }

        void input_angles::measure_facets( const std::unordered_set<std::uint64_t>& inner_edges )
        {
            // Joins the corners in one facet.
            support::union_find fans( m_triangles.size() );
            std::map<std::array<index_t, 2>, std::size_t> corner_at; // vertex, other end of an inner edge
            for_each_corner(
                [ & ]( std::size_t k, const corner& c )
                {
                    for ( const index_t x : { c.b, c.c } )
                    {
                        if ( !inner_edges.count( edge_key( c.a, x ) ) ) continue;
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
                    if ( !inner_edges.count( edge_key( c.a, c.b ) ) ) add_edge( c.a, lb );
                    if ( !inner_edges.count( edge_key( c.a, c.c ) ) ) add_edge( c.a, lc );
                } );
            // A fan all around its vertex has 360 degrees.
            for ( std::size_t k = 0; k < fans.size(); ++k )
                if ( fans.find( k ) == k && angle[ k ] < acute_angle ) m_vertices[ m_triangles[ k ] ].acute = true;
        }

        void input_angles::measure_segments( std::span<const index_t> segments )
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

        void input_angles::measure_segment_end( index_t a, const segment_end& at )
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

        std::unordered_map<std::uint64_t, double> input_angles::widths() const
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

        // Per input segment. Ordered, because it gives the order of the output.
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
                                                  unsigned threads )
    {
        std::unordered_set<std::uint64_t> inner_edges;
        if ( !facets.empty() ) inner_edges = tetramesh::surface::inner_edges( triangles, facets );
        input_angles input( mesh, triangles );
        if ( inner_edges.empty() )
            input.measure_triangles();
        else
            input.measure_facets( inner_edges );
        input.measure_segments( segments );

        protection_regions out;
        for ( index_t v = 0; v < input.vertices().size(); ++v )
        {
            const auto& [ acute, shortest_edge ] = input.vertices()[ v ];
            if ( acute && std::isfinite( shortest_edge ) ) out.add_ball( v, mesh.position( v ), shortest_edge );
        }
        const std::unordered_map<std::uint64_t, double> widths = input.widths();
        for ( const auto& [ key, angle ] : meshed_wedges( mesh, threads ) )
        {
            if ( !( angle * 180.0 / std::numbers::pi < acute_dihedral_deg ) ) continue;
            const auto width = widths.find( key );
            if ( width == widths.end() || !( width->second > 0 ) ) continue;
            const auto [ a, b ] = edge_vertices( key );
            out.add_capsule( { a, b }, mesh.position( a ), mesh.position( b ), width->second );
        }
        if ( !out.empty() ) out.build_grid();
        return out;
    }

    void protection_regions::add_ball( index_t v, const vec& center, double radius )
    {
        m_regions.push_back( { center, center, radius * radius } );
        m_vertex_ids.push_back( v );
        m_vertex_radii.push_back( radius );
    }

    void protection_regions::add_capsule( const input_segment& segment, const vec& a, const vec& b, double radius )
    {
        m_regions.push_back( { a, b, radius * radius } );
        m_segment_ids.insert( m_segment_ids.end(), segment.begin(), segment.end() );
        m_segment_radii.push_back( radius );
    }

    void protection_regions::build_grid()
    {
        for ( const double r : m_vertex_radii ) m_cell = std::max( m_cell, r );
        for ( const double r : m_segment_radii ) m_cell = std::max( m_cell, r );
        for ( std::uint32_t i = 0; i < m_regions.size(); ++i )
        {
            const auto& b = m_regions[ i ];
            const double r = std::sqrt( b.r2 );
            long long lo[ 3 ], hi[ 3 ];
            std::size_t cells = 1;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                lo[ k ] = cell_of( std::min( b.c0[ k ], b.c1[ k ] ) - r );
                hi[ k ] = cell_of( std::max( b.c0[ k ], b.c1[ k ] ) + r );
                cells *= static_cast<std::size_t>( hi[ k ] - lo[ k ] + 1 );
            }
            if ( cells > 4096 )
            {
                m_everywhere.push_back( i );
                continue;
            }
            for ( long long x = lo[ 0 ]; x <= hi[ 0 ]; ++x )
                for ( long long y = lo[ 1 ]; y <= hi[ 1 ]; ++y )
                    for ( long long z = lo[ 2 ]; z <= hi[ 2 ]; ++z ) m_grid[ cell_key( x, y, z ) ].push_back( i );
        }
    }

    bool protection_regions::inside( const region& b, const vec& p )
    {
        return geometry::segment_distance2( p, b.c0, b.c1 ) < b.r2;
    }

    std::uint64_t protection_regions::cell_key( long long x, long long y, long long z )
    {
        return ( static_cast<std::uint64_t>( x & 0x1fffff ) << 42 ) |
               ( static_cast<std::uint64_t>( y & 0x1fffff ) << 21 ) | static_cast<std::uint64_t>( z & 0x1fffff );
    }

    long long protection_regions::cell_of( double x ) const
    {
        return static_cast<long long>( std::floor( x / m_cell ) );
    }

    bool protection_regions::contains( const vec& p ) const
    {
        bool hit = false;
        for_each_at( p,
                     [ & ]( const region& )
                     {
                         hit = true;
                         return false;
                     } );
        return hit;
    }

    double protection_regions::largest_r2( const vec& p ) const
    {
        double r2 = 0;
        for_each_at( p,
                     [ & ]( const region& b )
                     {
                         r2 = std::max( r2, b.r2 );
                         return true;
                     } );
        return r2;
    }
} // namespace tetramesh::refine
