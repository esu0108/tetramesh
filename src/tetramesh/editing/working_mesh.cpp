#include "tetramesh/editing/working_mesh.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace tetramesh::editing
{
    std::vector<edge_of_region> working_mesh::all_edges() const
    {
        std::vector<edge_of_region> edges_of_all;
        for ( index_t t = 0; t < tr.slot_count(); ++t )
            if ( is_tetrahedron( t ) )
                for_each_edge( tr.tet( t ).v,
                               [ & ]( index_t a, index_t b )
                               {
                                   edges_of_all.push_back( { edge_key( a, b ), region[ t ] } );
                               } );
        std::stable_sort( edges_of_all.begin(), edges_of_all.end(),
                          []( const edge_of_region& a, const edge_of_region& b )
                          {
                              return a.key < b.key;
                          } );
        edges_of_all.erase( std::unique( edges_of_all.begin(), edges_of_all.end(),
                                         []( const edge_of_region& a, const edge_of_region& b )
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

    std::vector<sizing::region_border> working_mesh::region_borders() const
    {
        std::vector<sizing::region_border> borders;
        for ( index_t t = 0; t < tr.slot_count(); ++t )
        {
            if ( !is_tetrahedron( t ) ) continue;
            const auto& tet = tr.tet( t );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t u = tet.adj[ i ] >> 2;
                if ( u < t || !is_tetrahedron( u ) || region[ t ] == region[ u ] ) continue;
                const triple f = support::inward_face( tet.v, i );
                borders.push_back(
                    { { position( f[ 0 ] ), position( f[ 1 ] ), position( f[ 2 ] ) }, { region[ t ], region[ u ] } } );
            }
        }
        return borders;
    }
} // namespace tetramesh::editing
