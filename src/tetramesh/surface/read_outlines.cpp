#include "tetramesh/surface/read_outlines.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <set>
#include <utility>

namespace tetramesh::surface
{
    namespace
    {
        // The edges around the triangles with the id, which are to their left.
        std::vector<std::vector<index_t>> loops_of( const split_surface& surface, index_t source,
                                                    std::int32_t surface_id )
        {
            std::set<std::pair<index_t, index_t>> edges;
            for ( const index_t t : surface.parts( source ) )
            {
                if ( surface.surface_id( t ) != surface_id ) continue;
                const auto& corners = surface.triangles()[ t ];
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const index_t a = corners[ i ], b = corners[ ( i + 1 ) % 3 ];
                    if ( edges.erase( { b, a } ) == 0 ) edges.insert( { a, b } );
                }
            }
            std::vector<std::vector<index_t>> out;
            while ( !edges.empty() )
            {
                std::vector<index_t> loop;
                // As many edges begin as end at each vertex, so this ends where it began.
                index_t at = edges.begin()->first;
                for ( auto e = edges.begin(); e != edges.end() && e->first == at; e = edges.lower_bound( { at, 0 } ) )
                {
                    loop.push_back( at );
                    at = e->second;
                    edges.erase( e );
                }
                out.push_back( std::move( loop ) );
            }
            return out;
        }

        // The vertices where more than two edges between different ids meet.
        std::set<index_t> branches_of( const split_surface& surface, index_t source )
        {
            std::map<std::pair<index_t, index_t>, std::int32_t> ids; // to the left of the edge
            for ( const index_t t : surface.parts( source ) )
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const auto& corners = surface.triangles()[ t ];
                    ids[ { corners[ i ], corners[ ( i + 1 ) % 3 ] } ] = surface.surface_id( t );
                }
            std::map<index_t, int> count;
            for ( const auto& [ edge, id ] : ids )
            {
                const auto other = ids.find( { edge.second, edge.first } );
                if ( other != ids.end() && other->second != id ) ++count[ edge.first ];
            }
            std::set<index_t> out;
            for ( const auto& [ v, edges ] : count )
                if ( edges > 2 ) out.insert( v );
            return out;
        }

        struct loop_vertex
        {
            index_t v;
            triangle_position at;
            std::array<bool, 3> edges; // of the input triangle, that it is on
            bool branches;             // more than two edges between different ids meet there

            [[nodiscard]] corner_place place() const
            {
                const auto count = std::ranges::count( edges, true );
                return count == 0 ? corner_place::inside : count == 1 ? corner_place::on_edge : corner_place::at_corner;
            }
        };

        bool are_on_one_edge( const loop_vertex& a, const loop_vertex& b )
        {
            return ( a.edges[ 0 ] && b.edges[ 0 ] ) || ( a.edges[ 1 ] && b.edges[ 1 ] ) ||
                   ( a.edges[ 2 ] && b.edges[ 2 ] );
        }

        // Such as where two volumes meet.
        bool is_straight( const split_surface& surface, const loop_vertex& before, const loop_vertex& x,
                          const loop_vertex& after )
        {
            if ( x.branches ) return false;
            switch ( x.place() )
            {
            case corner_place::inside:
            {
                const double rounding = 4 * surface.rounding();
                return geometry::segment_distance2( surface.point( x.v ), surface.point( before.v ),
                                                    surface.point( after.v ) ) <= rounding * rounding;
            }
            case corner_place::on_edge:
                return are_on_one_edge( before, x ) && are_on_one_edge( x, after );
            case corner_place::at_corner:
                return false;
            }
            return false;
        }

        outline_loop corners_of( const split_surface& surface, index_t source, const std::vector<index_t>& loop,
                                 const std::set<index_t>& branches )
        {
            std::vector<loop_vertex> vertices, kept;
            for ( const index_t v : loop )
            {
                const triangle_position at = surface.position_in( source, v );
                vertices.push_back( { v, at, input_edges_at( at ), branches.contains( v ) } );
            }
            for ( std::size_t k = 0; k < vertices.size(); ++k )
                if ( !is_straight( surface, kept.empty() ? vertices.back() : kept.back(), vertices[ k ],
                                   vertices[ ( k + 1 ) % vertices.size() ] ) )
                    kept.push_back( vertices[ k ] );
            outline_loop out;
            for ( std::size_t k = 0; k < kept.size(); ++k )
            {
                const loop_vertex &x = kept[ k ], &next = kept[ ( k + 1 ) % kept.size() ];
                outline_corner c{ x.at, x.place(), 0, !are_on_one_edge( x, next ), x.v };
                // Edge i ends at corner i + 1.
                for ( std::size_t i = 0; i < 3; ++i )
                    if ( x.edges[ i ] && ( c.place == corner_place::on_edge || x.edges[ ( i + 2 ) % 3 ] ) ) c.index = i;
                out.push_back( c );
            }
            return out;
        }
    } // namespace

    std::vector<outline> read_outlines( const split_surface& surface, std::int32_t surface_id )
    {
        std::vector<outline> out;
        for ( index_t source = 0; source < surface.input_triangle_count(); ++source )
        {
            const auto loops = loops_of( surface, source, surface_id );
            if ( loops.empty() ) continue;
            const std::set<index_t> branches = branches_of( surface, source );
            outline o{ source, {} };
            for ( const auto& loop : loops )
                if ( outline_loop corners = corners_of( surface, source, loop, branches ); corners.size() >= 3 )
                    o.loops.push_back( std::move( corners ) );
            if ( !o.loops.empty() ) out.push_back( std::move( o ) );
        }
        return out;
    }
} // namespace tetramesh::surface
