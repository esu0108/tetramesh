#include "tetramesh/editing/constrained_mesh.hpp"

#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/support/grow.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace tetramesh::editing
{
    constrained_mesh::constrained_mesh( delaunay::triangulation tr, face_map faces, edge_map edges,
                                        std::vector<std::int32_t> regions )
        : m_tr( std::move( tr ) ), m_faces( std::move( faces ) ), m_edges( std::move( edges ) ),
          m_regions( std::move( regions ) )
    {
        support::grow_to( m_regions, m_tr.slot_count(), std::int32_t{ 0 } );
    }

    // Before the change: its slots can be used again.
    std::vector<std::int32_t> constrained_mesh::regions_of( std::span<const index_t> tetrahedra ) const
    {
        std::vector<std::int32_t> regions;
        regions.reserve( tetrahedra.size() );
        for ( const index_t t : tetrahedra ) regions.push_back( m_regions[ t ] );
        return regions;
    }

    void constrained_mesh::set_regions( std::span<const index_t> tetrahedra, std::span<const std::int32_t> regions )
    {
        // In a round, begin_round() has made room.
        support::grow_to( m_regions, m_tr.slot_count(), std::int32_t{ 0 } );
        for ( std::size_t k = 0; k < tetrahedra.size(); ++k ) m_regions[ tetrahedra[ k ] ] = regions[ k ];
    }

    bool constrained_mesh::replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> now,
                                    std::span<const index_t> parents, std::vector<index_t>& created,
                                    region_context* in_round, index_t removed_vertex )
    {
        const std::vector<std::int32_t> regions = regions_of( parents );
        if ( !m_tr.replace_tetrahedra( old, now, &created, in_round, removed_vertex ) ) return false;
        set_regions( created, regions );
        return true;
    }

    bool constrained_mesh::insert( index_t p, std::span<const index_t> old, std::span<const tetrahedron_vertices> now,
                                   std::span<const index_t> parents, std::vector<index_t>& created )
    {
        const std::vector<std::int32_t> regions = regions_of( parents );
        if ( !m_tr.insert_by_replacement( p, old, now, &created ) ) return false;
        set_regions( created, regions );
        return true;
    }

    std::optional<std::vector<index_t>> constrained_mesh::insert( index_t p, const delaunay::cavity& cavity,
                                                                  region_context* in_round )
    {
        std::vector<std::int32_t> regions;
        regions.reserve( cavity.boundary.size() );
        for ( const auto& face : cavity.boundary ) regions.push_back( m_regions[ face.owner ] );
        auto created = m_tr.commit_cavity( p, cavity, in_round );
        if ( !created ) return std::nullopt;
        set_regions( *created, regions );
        return std::move( *created );
    }

    void constrained_mesh::begin_round( std::span<region_context> regions, std::span<const std::size_t> tetrahedra,
                                        std::span<const std::size_t> points,
                                        std::span<const std::size_t> segment_points,
                                        std::span<const std::size_t> facet_points )
    {
        m_tr.begin_round( regions, tetrahedra, points, segment_points, facet_points );
        support::grow_to( m_regions, m_tr.slot_count(), std::int32_t{ 0 } );
    }

    std::vector<edge_of_region> constrained_mesh::all_edges() const
    {
        std::vector<edge_of_region> edges_of_all;
        for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            if ( is_tetrahedron( t ) )
                for_each_edge( m_tr.tet( t ).v,
                               [ & ]( index_t a, index_t b )
                               {
                                   edges_of_all.push_back( { edge_key( a, b ), m_regions[ t ] } );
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

    std::vector<index_t> constrained_mesh::compact()
    {
        std::vector<index_t> new_id = m_tr.compact_vertices();
        face_map renamed_faces;
        for ( const auto& [ f, facet ] : m_faces )
            renamed_faces[ support::sorted( { new_id[ f[ 0 ] ], new_id[ f[ 1 ] ], new_id[ f[ 2 ] ] } ) ] = facet;
        m_faces = std::move( renamed_faces );
        edge_map renamed_edges;
        for ( const auto& [ k, segment ] : m_edges )
        {
            const auto [ u, v ] = edge_vertices( k );
            // Input points keep their ids.
            renamed_edges[ edge_key( new_id[ u ], new_id[ v ] ) ] = segment;
        }
        m_edges = std::move( renamed_edges );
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

    std::vector<sizing::region_border> constrained_mesh::region_borders() const
    {
        std::vector<sizing::region_border> borders;
        for ( index_t t = 0; t < m_tr.slot_count(); ++t )
        {
            if ( !is_tetrahedron( t ) ) continue;
            const auto& tet = m_tr.tet( t );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t u = tet.adj[ i ] >> 2;
                if ( u < t || !is_tetrahedron( u ) || m_regions[ t ] == m_regions[ u ] ) continue;
                const triple f = support::inward_face( tet.v, i );
                borders.push_back( { { position( f[ 0 ] ), position( f[ 1 ] ), position( f[ 2 ] ) },
                                     { m_regions[ t ], m_regions[ u ] } } );
            }
        }
        return borders;
    }
} // namespace tetramesh::editing
