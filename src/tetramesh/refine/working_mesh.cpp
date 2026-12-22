#include "tetramesh/refine/working_mesh.hpp"

#include <algorithm>
#include <limits>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    std::vector<meshed_edge> working_mesh::meshed_edges() const
    {
        std::vector<meshed_edge> edges_of_all;
        for ( index_t t = 0; t < tr.slot_count(); ++t )
            if ( usable( t ) )
                for_each_edge( tr.tet( t ).v,
                               [ & ]( index_t a, index_t b )
                               {
                                   edges_of_all.push_back( { edge_key( a, b ), region[ t ] } );
                               } );
        std::stable_sort( edges_of_all.begin(), edges_of_all.end(),
                          []( const meshed_edge& a, const meshed_edge& b )
                          {
                              return a.key < b.key;
                          } );
        edges_of_all.erase( std::unique( edges_of_all.begin(), edges_of_all.end(),
                                         []( const meshed_edge& a, const meshed_edge& b )
                                         {
                                             return a.key == b.key;
                                         } ),
                            edges_of_all.end() );
        return edges_of_all;
    }

    std::vector<index_t> working_mesh::compact()
    {
        std::vector<index_t> new_id = tr.compact_vertices();
        face_map renamed_faces;
        for ( const auto& [ f, facet ] : faces )
            renamed_faces[ support::sorted( { new_id[ f[ 0 ] ], new_id[ f[ 1 ] ], new_id[ f[ 2 ] ] } ) ] = facet;
        faces = std::move( renamed_faces );
        edge_map renamed_edges;
        for ( const auto& [ k, segment ] : edges )
        {
            const auto [ u, v ] = edge_vertices( k );
            // Input points keep their ids.
            renamed_edges[ edge_key( new_id[ u ], new_id[ v ] ) ] = segment;
        }
        edges = std::move( renamed_edges );
        return new_id;
    }

    double segment_parameter( const geometry::point_store& store, index_t v, const input_segment& segment )
    {
        if ( v == segment[ 0 ] ) return 0.0;
        if ( v == segment[ 1 ] ) return 1.0;
        if ( store.kind( v ) != geometry::point_kind::segment ) return std::numeric_limits<double>::quiet_NaN();
        const auto& q = store.segment_point( v );
        if ( q.a == segment[ 0 ] && q.b == segment[ 1 ] ) return q.t;
        if ( q.a == segment[ 1 ] && q.b == segment[ 0 ] ) return 1.0 - q.t;
        return std::numeric_limits<double>::quiet_NaN();
    }
} // namespace tetramesh::refine
