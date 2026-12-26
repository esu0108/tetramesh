#include "tetramesh/surface/coplanar.hpp"

#include "tetramesh/geometry/uncertain_predicates.hpp"
#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <utility>

namespace tetramesh::surface
{
    namespace
    {
        using geometry::sign;
        using support::directed_edge_key;
        using support::edge_key;

        // Number of triangles at each edge.
        support::edge_hash_map<unsigned> edge_uses( std::span<const index_t> triangles )
        {
            support::edge_hash_map<unsigned> uses;
            uses.reserve( triangles.size() );
            for ( std::size_t t = 0; 3 * t + 2 < triangles.size(); ++t )
                for ( std::size_t k = 0; k < 3; ++k )
                    ++uses[ edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] ) ];
            return uses;
        }
    } // namespace

    std::vector<index_t> coplanar_groups( const geometry::point_store& store, std::span<const index_t> triangles,
                                          std::span<const std::int32_t> surface_ids, std::size_t& group_count )
    {
        const std::size_t n = triangles.size() / 3;
        support::edge_hash_map<index_t> owner; // directed edge -> triangle
        owner.reserve( 3 * n );
        for ( std::size_t t = 0; t < n; ++t )
            for ( std::size_t k = 0; k < 3; ++k )
                owner[ directed_edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] ) ] =
                    static_cast<index_t>( t );
        const support::edge_hash_map<unsigned> uses = edge_uses( triangles );
        support::union_find uf( n );
        for ( std::size_t t = 0; t < n; ++t )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const index_t a = triangles[ 3 * t + k ], b = triangles[ 3 * t + ( k + 1 ) % 3 ],
                              c = triangles[ 3 * t + ( k + 2 ) % 3 ];
                auto it = owner.find( directed_edge_key( b, a ) );
                if ( it == owner.end() || it->second < t || uses.at( edge_key( a, b ) ) != 2 ) continue;
                const index_t u = it->second;
                if ( !surface_ids.empty() && surface_ids[ t ] != surface_ids[ u ] ) continue;
                index_t d = invalid_index;
                for ( std::size_t j = 0; j < 3; ++j )
                {
                    const index_t x = triangles[ 3 * u + j ];
                    if ( x != a && x != b ) d = x;
                }
                const bool coplanar = store.has_planes() ? geometry::share_plane( store, a, b, c, d )
                                                         : geometry::orient3d( store, a, b, c, d ) == sign::zero;
                if ( coplanar ) uf.unite( t, u );
            }
        }
        // In the order of their smallest triangle.
        std::vector<index_t> label( n, invalid_index ), groups( n );
        group_count = 0;
        for ( std::size_t t = 0; t < n; ++t )
        {
            const std::size_t r = uf.find( t );
            if ( label[ r ] == invalid_index ) label[ r ] = static_cast<index_t>( group_count++ );
            groups[ t ] = label[ r ];
        }
        return groups;
    }

    namespace
    {
        // Flips edges inside the groups.
        class group_flipper
        {
        public:
            group_flipper( const geometry::point_store& store, coplanar_facets& facets )
                : m_store( store ), m_facets( facets ), m_uses( edge_uses( facets.triangles ) ),
                  m_axis( facets.group_count, -1 )
            {
                m_owner.reserve( facets.triangles.size() );
                for ( std::size_t t = 0; t < facets.triangle_groups.size(); ++t )
                {
                    add( static_cast<index_t>( t ) );
                    int& axis = m_axis[ facets.triangle_groups[ t ] ];
                    const index_t* v = corners( static_cast<index_t>( t ) );
                    if ( axis < 0 ) axis = geometry::projection_axis( store, v[ 0 ], v[ 1 ], v[ 2 ] );
                }
            }

            // The triangles ( a, b, c ) and ( b, a, d ) at an edge ab.
            struct triangle_pair
            {
                index_t a, b, c, d;
                index_t t1, t2;
            };

            // The triangles at a directed edge that may be flipped.
            [[nodiscard]] std::optional<triangle_pair> pair_at( std::uint64_t edge ) const
            {
                const auto [ a, b ] = support::edge_vertices( edge );
                const auto i1 = m_owner.find( directed_edge_key( a, b ) );
                const auto i2 = m_owner.find( directed_edge_key( b, a ) );
                if ( i1 == m_owner.end() || i2 == m_owner.end() ) return std::nullopt;
                const std::uint64_t key = edge_key( a, b );
                if ( const auto u = m_uses.find( key ); u != m_uses.end() && u->second != 2 ) return std::nullopt;
                if ( m_facets.fixed.count( key ) != 0 ) return std::nullopt;
                const index_t t1 = i1->second, t2 = i2->second;
                if ( m_facets.triangle_groups[ t1 ] != m_facets.triangle_groups[ t2 ] ) return std::nullopt;
                return triangle_pair{ a, b, third( t1, a, b ), third( t2, a, b ), t1, t2 };
            }

            // They become ( a, d, c ) and ( b, c, d ). False if the quadrilateral is not
            // strictly convex.
            bool flip( const triangle_pair& p )
            {
                const int axis = m_axis[ m_facets.triangle_groups[ p.t1 ] ];
                const sign side = geometry::orient2d_dropped( m_store, p.a, p.b, p.c, axis );
                if ( side == sign::zero || geometry::orient2d_dropped( m_store, p.a, p.d, p.c, axis ) != side ||
                     geometry::orient2d_dropped( m_store, p.b, p.c, p.d, axis ) != side )
                    return false;
                remove( p.t1 );
                remove( p.t2 );
                std::ranges::copy( std::array{ p.a, p.d, p.c }, corners( p.t1 ) );
                std::ranges::copy( std::array{ p.b, p.c, p.d }, corners( p.t2 ) );
                add( p.t1 );
                add( p.t2 );
                ++m_facets.flips;
                return true;
            }

        private:
            [[nodiscard]] index_t* corners( index_t t ) { return &m_facets.triangles[ 3 * std::size_t{ t } ]; }
            [[nodiscard]] const index_t* corners( index_t t ) const
            {
                return &m_facets.triangles[ 3 * std::size_t{ t } ];
            }
            [[nodiscard]] index_t third( index_t t, index_t a, index_t b ) const
            {
                const index_t* v = corners( t );
                for ( std::size_t k = 0; k < 2; ++k )
                    if ( v[ k ] != a && v[ k ] != b ) return v[ k ];
                return v[ 2 ];
            }
            void add( index_t t )
            {
                const index_t* v = corners( t );
                for ( std::size_t k = 0; k < 3; ++k ) m_owner[ directed_edge_key( v[ k ], v[ ( k + 1 ) % 3 ] ) ] = t;
            }
            void remove( index_t t )
            {
                const index_t* v = corners( t );
                for ( std::size_t k = 0; k < 3; ++k ) m_owner.erase( directed_edge_key( v[ k ], v[ ( k + 1 ) % 3 ] ) );
            }

            const geometry::point_store& m_store;
            coplanar_facets& m_facets;
            support::edge_hash_map<unsigned> m_uses;
            support::edge_hash_map<index_t> m_owner; // directed edge -> triangle
            std::vector<int> m_axis;                 // per group: of the projection
        };

        // The directed edges of the triangles, those of the first triangle last.
        std::vector<std::uint64_t> directed_edges( std::span<const index_t> triangles )
        {
            std::vector<std::uint64_t> edges;
            edges.reserve( triangles.size() );
            for ( std::size_t t = triangles.size() / 3; t-- > 0; )
                for ( std::size_t k = 3; k-- > 0; )
                    edges.push_back( directed_edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] ) );
            return edges;
        }
    } // namespace

    coplanar_facets retriangulate_coplanar( const geometry::point_store& store, std::span<const index_t> triangles,
                                            std::span<const std::int32_t> surface_ids,
                                            std::span<const index_t> fixed_segments )
    {
        coplanar_facets out;
        for ( std::size_t s = 0; 2 * s + 1 < fixed_segments.size(); ++s )
            out.fixed.insert( edge_key( fixed_segments[ 2 * s ], fixed_segments[ 2 * s + 1 ] ) );
        out.input_groups = coplanar_groups( store, triangles, surface_ids, out.group_count );
        out.triangles.assign( triangles.begin(), triangles.end() );
        out.triangle_groups = out.input_groups;
        group_flipper flipper( store, out );
        // Lawson flips in the plane always end.
        std::vector<std::uint64_t> stack = directed_edges( out.triangles );
        while ( !stack.empty() )
        {
            const auto p = flipper.pair_at( stack.back() );
            stack.pop_back();
            if ( !p || geometry::incircle_coplanar( store, p->a, p->b, p->c, p->d ) != sign::positive ||
                 !flipper.flip( *p ) )
                continue;
            for ( const auto& [ x, y ] : { std::pair{ p->a, p->d }, { p->d, p->b }, { p->b, p->c }, { p->c, p->a } } )
                stack.push_back( directed_edge_key( x, y ) );
        }
        return out;
    }

    std::vector<index_t> first_triangles( std::span<const index_t> triangle_groups )
    {
        std::vector<index_t> first( triangle_groups.size(), invalid_index ), out;
        out.reserve( triangle_groups.size() );
        for ( const index_t group : triangle_groups )
        {
            if ( first[ group ] == invalid_index ) first[ group ] = static_cast<index_t>( out.size() );
            out.push_back( first[ group ] );
        }
        return out;
    }

    std::vector<std::int32_t> group_surface_ids( std::span<const index_t> triangle_groups,
                                                 std::span<const index_t> input_groups,
                                                 std::span<const std::int32_t> surface_ids )
    {
        if ( surface_ids.empty() ) return {};
        std::vector<std::int32_t> of_group( input_groups.size(), 0 ), out;
        for ( std::size_t t = 0; t < input_groups.size(); ++t ) of_group[ input_groups[ t ] ] = surface_ids[ t ];
        out.reserve( triangle_groups.size() );
        for ( const index_t group : triangle_groups ) out.push_back( of_group[ group ] );
        return out;
    }

    std::unordered_set<std::uint64_t> inner_edges( std::span<const index_t> triangles,
                                                   std::span<const index_t> facet_of )
    {
        support::edge_hash_map<std::pair<index_t, unsigned>> first; // edge -> facet, number of triangles
        std::unordered_set<std::uint64_t> inner;
        for ( std::size_t t = 0; 3 * t + 2 < triangles.size(); ++t )
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const auto key = edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] );
                auto [ it, fresh ] = first.emplace( key, std::pair{ facet_of[ t ], 1u } );
                if ( !fresh && ++it->second.second == 2 && it->second.first == facet_of[ t ] ) inner.insert( key );
                if ( it->second.second == 3 ) inner.erase( key );
            }
        return inner;
    }

    void match_inner_edges( const delaunay::triangulation& tr, coplanar_facets& facets )
    {
        group_flipper flipper( tr.store(), facets );
        // Each edge once.
        std::vector<std::uint64_t> stack = directed_edges( facets.triangles );
        std::erase_if( stack,
                       []( std::uint64_t edge )
                       {
                           const auto [ a, b ] = support::edge_vertices( edge );
                           return a > b;
                       } );
        // Ends: each flip replaces an edge the tetrahedralization lacks by one it has.
        while ( !stack.empty() )
        {
            const auto p = flipper.pair_at( stack.back() );
            stack.pop_back();
            if ( !p || tr.has_edge( p->a, p->b ) || !tr.has_edge( p->c, p->d ) || !flipper.flip( *p ) ) continue;
            for ( const auto& [ x, y ] : { std::pair{ p->a, p->d }, { p->d, p->b }, { p->b, p->c }, { p->c, p->a } } )
                stack.push_back( edge_key( x, y ) );
        }
    }
} // namespace tetramesh::surface
