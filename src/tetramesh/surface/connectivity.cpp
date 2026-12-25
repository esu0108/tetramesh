#include "tetramesh/surface/connectivity.hpp"

#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <tuple>
#include <vector>

namespace tetramesh::surface
{
    namespace
    {
        std::size_t set_count( support::union_find& sets )
        {
            std::size_t count = 0;
            for ( std::size_t i = 0; i < sets.size(); ++i ) count += sets.find( i ) == i ? 1u : 0u;
            return count;
        }
    } // namespace

    connectivity connectivity_of( std::span<const std::array<index_t, 3>> triangles )
    {
        struct edge
        {
            index_t from;
            index_t to;
            std::size_t triangle;
        };
        const auto ends = []( const edge& e )
        {
            return std::tuple( e.from, e.to );
        };
        std::vector<edge> edges;
        for ( std::size_t t = 0; t < triangles.size(); ++t )
            for ( std::size_t i = 0; i < 3; ++i )
                edges.push_back( { triangles[ t ][ i ], triangles[ t ][ ( i + 1 ) % 3 ], t } );
        std::ranges::sort( edges, {}, ends );

        connectivity out;
        support::union_find by_edges( triangles.size() ), by_vertices( triangles.size() );
        std::unordered_map<index_t, std::size_t> first; // triangle of a vertex
        for ( const edge& e : edges )
        {
            by_vertices.unite( e.triangle, first.try_emplace( e.from, e.triangle ).first->second );
            const auto opposite = std::ranges::lower_bound( edges, std::tuple( e.to, e.from ), {}, ends );
            const bool connected = opposite != edges.end() && ends( *opposite ) == std::tuple( e.to, e.from );
            if ( connected ) by_edges.unite( e.triangle, opposite->triangle );
            // An open fan begins at an edge that connects nothing; a closed one has none.
            out.fans[ e.from ] += connected ? 0u : 1u;
        }
        for ( auto& [ v, count ] : out.fans ) count = std::max( count, std::size_t{ 1 } );
        out.pieces = set_count( by_edges );
        out.separate_pieces = set_count( by_vertices );
        return out;
    }
} // namespace tetramesh::surface
