#include "tetramesh/surface/coplanar.hpp"

#include "tetramesh/geometry/tolerant_predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <unordered_map>
#include <utility>

namespace tetramesh::surface
{
    namespace
    {
        using geometry::sign;
        using support::directed_edge_key;
        using support::edge_key;

        // Number of triangles at each edge.
        std::unordered_map<std::uint64_t, unsigned> edge_uses( std::span<const index_t> triangles )
        {
            std::unordered_map<std::uint64_t, unsigned> uses;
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
        std::unordered_map<std::uint64_t, index_t> owner; // directed edge -> triangle
        owner.reserve( 3 * n );
        for ( std::size_t t = 0; t < n; ++t )
            for ( std::size_t k = 0; k < 3; ++k )
                owner[ directed_edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] ) ] =
                    static_cast<index_t>( t );
        const std::unordered_map<std::uint64_t, unsigned> uses = edge_uses( triangles );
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
        auto& tri = out.triangles;
        const std::size_t n = tri.size() / 3;
        std::unordered_map<std::uint64_t, index_t> owner;
        owner.reserve( 3 * n );
        auto set_owner = [ & ]( index_t t )
        {
            for ( std::size_t k = 0; k < 3; ++k )
                owner[ directed_edge_key( tri[ 3 * t + k ], tri[ 3 * t + ( k + 1 ) % 3 ] ) ] = t;
        };
        for ( std::size_t t = 0; t < n; ++t ) set_owner( static_cast<index_t>( t ) );
        // per group
        std::vector<int> axis( out.group_count, -1 );
        for ( std::size_t t = 0; t < n; ++t )
        {
            int& ax = axis[ out.triangle_groups[ t ] ];
            if ( ax < 0 ) ax = geometry::projection_axis( store, tri[ 3 * t ], tri[ 3 * t + 1 ], tri[ 3 * t + 2 ] );
        }
        // Lawson flips in the plane always end.
        const std::unordered_map<std::uint64_t, unsigned> uses = edge_uses( triangles );
        std::vector<std::uint64_t> stack;
        for ( std::size_t t = 0; t < n; ++t )
            for ( std::size_t k = 0; k < 3; ++k )
                stack.push_back( directed_edge_key( tri[ 3 * t + k ], tri[ 3 * t + ( k + 1 ) % 3 ] ) );
        std::reverse( stack.begin(), stack.end() );
        while ( !stack.empty() )
        {
            const std::uint64_t e = stack.back();
            stack.pop_back();
            const auto [ a, b ] = support::edge_vertices( e );
            auto i1 = owner.find( directed_edge_key( a, b ) );
            auto i2 = owner.find( directed_edge_key( b, a ) );
            if ( i1 == owner.end() || i2 == owner.end() ) continue;
            if ( const auto u = uses.find( edge_key( a, b ) ); u != uses.end() && u->second != 2 ) continue;
            if ( out.fixed.count( edge_key( a, b ) ) ) continue;
            const index_t t1 = i1->second, t2 = i2->second;
            if ( out.triangle_groups[ t1 ] != out.triangle_groups[ t2 ] ) continue;
            auto third = [ & ]( index_t t )
            {
                for ( std::size_t j = 0; j < 3; ++j )
                {
                    const index_t x = tri[ 3 * t + j ];
                    if ( x != a && x != b ) return x;
                }
                return invalid_index;
            };
            const index_t c = third( t1 ), d = third( t2 );
            if ( geometry::incircle_coplanar( store, a, b, c, d ) != sign::positive ) continue;
            // ( a, b, c ) and ( b, a, d ) become ( a, d, c ) and ( b, c, d ), if the
            // quadrilateral is strictly convex.
            const int ax = axis[ out.triangle_groups[ t1 ] ];
            const sign o = geometry::orient2d_dropped( store, a, b, c, ax );
            if ( geometry::orient2d_dropped( store, a, d, c, ax ) != o ||
                 geometry::orient2d_dropped( store, b, c, d, ax ) != o )
                continue;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                owner.erase( directed_edge_key( tri[ 3 * t1 + k ], tri[ 3 * t1 + ( k + 1 ) % 3 ] ) );
                owner.erase( directed_edge_key( tri[ 3 * t2 + k ], tri[ 3 * t2 + ( k + 1 ) % 3 ] ) );
            }
            tri[ 3 * t1 ] = a, tri[ 3 * t1 + 1 ] = d, tri[ 3 * t1 + 2 ] = c;
            tri[ 3 * t2 ] = b, tri[ 3 * t2 + 1 ] = c, tri[ 3 * t2 + 2 ] = d;
            set_owner( t1 );
            set_owner( t2 );
            ++out.flips;
            for ( std::uint64_t x : { directed_edge_key( a, d ), directed_edge_key( d, b ), directed_edge_key( b, c ),
                                      directed_edge_key( c, a ) } )
                stack.push_back( x );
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
        std::unordered_map<std::uint64_t, std::pair<index_t, unsigned>> first; // edge -> facet, number of triangles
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

    std::size_t match_inner_edges( const delaunay::triangulation& tr, coplanar_facets& facets )
    {
        const auto& store = tr.store();
        auto& tri = facets.triangles;
        const std::size_t nt = tri.size() / 3;
        std::unordered_map<std::uint64_t, index_t> owner; // directed edge -> triangle
        const auto set_owner = [ & ]( std::size_t t )
        {
            for ( std::size_t k = 0; k < 3; ++k )
                owner[ directed_edge_key( tri[ 3 * t + k ], tri[ 3 * t + ( k + 1 ) % 3 ] ) ] =
                    static_cast<index_t>( t );
        };
        for ( std::size_t t = 0; t < nt; ++t ) set_owner( t );
        const std::unordered_map<std::uint64_t, unsigned> uses = edge_uses( tri );
        // In a fixed order.
        std::vector<std::uint64_t> stack;
        for ( std::size_t t = nt; t-- > 0; )
            for ( std::size_t k = 3; k-- > 0; )
                if ( tri[ 3 * t + k ] < tri[ 3 * t + ( k + 1 ) % 3 ] )
                    stack.push_back( directed_edge_key( tri[ 3 * t + k ], tri[ 3 * t + ( k + 1 ) % 3 ] ) );
        std::size_t flips = 0;
        // Ends: each flip replaces an edge the tetrahedralization lacks by one it has.
        while ( !stack.empty() )
        {
            const std::uint64_t e = stack.back();
            stack.pop_back();
            const auto [ a, b ] = support::edge_vertices( e );
            const auto i1 = owner.find( directed_edge_key( a, b ) ), i2 = owner.find( directed_edge_key( b, a ) );
            if ( i1 == owner.end() || i2 == owner.end() ) continue;
            if ( const auto u = uses.find( edge_key( a, b ) ); u != uses.end() && u->second != 2 ) continue;
            if ( facets.fixed.count( edge_key( a, b ) ) ) continue;
            const index_t t1 = i1->second, t2 = i2->second;
            if ( facets.triangle_groups[ t1 ] != facets.triangle_groups[ t2 ] ) continue;
            if ( tr.has_edge( a, b ) ) continue;
            const auto third = [ & ]( index_t t )
            {
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const index_t x = tri[ 3 * std::size_t{ t } + k ];
                    if ( x != a && x != b ) return x;
                }
                return invalid_index;
            };
            const index_t c = third( t1 ), d = third( t2 );
            if ( !tr.has_edge( c, d ) ) continue;
            // ( a, b, c ) and ( b, a, d ) become ( a, d, c ) and ( b, c, d ), if the
            // quadrilateral is strictly convex.
            const int ax = geometry::projection_axis( store, a, b, c );
            if ( ax < 0 ) continue;
            const sign o = geometry::orient2d_dropped( store, a, b, c, ax );
            if ( o == sign::zero || geometry::orient2d_dropped( store, a, d, c, ax ) != o ||
                 geometry::orient2d_dropped( store, b, c, d, ax ) != o )
                continue;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                owner.erase( directed_edge_key( tri[ 3 * std::size_t{ t1 } + k ],
                                                tri[ 3 * std::size_t{ t1 } + ( k + 1 ) % 3 ] ) );
                owner.erase( directed_edge_key( tri[ 3 * std::size_t{ t2 } + k ],
                                                tri[ 3 * std::size_t{ t2 } + ( k + 1 ) % 3 ] ) );
            }
            tri[ 3 * std::size_t{ t1 } ] = a, tri[ 3 * std::size_t{ t1 } + 1 ] = d,
                                       tri[ 3 * std::size_t{ t1 } + 2 ] = c;
            tri[ 3 * std::size_t{ t2 } ] = b, tri[ 3 * std::size_t{ t2 } + 1 ] = c,
                                       tri[ 3 * std::size_t{ t2 } + 2 ] = d;
            set_owner( t1 );
            set_owner( t2 );
            ++flips;
            for ( const auto& [ x, y ] :
                  { std::pair{ a, d }, std::pair{ d, b }, std::pair{ b, c }, std::pair{ c, a } } )
                stack.push_back( directed_edge_key( std::min( x, y ), std::max( x, y ) ) );
        }
        facets.flips += flips;
        return flips;
    }
} // namespace tetramesh::surface
