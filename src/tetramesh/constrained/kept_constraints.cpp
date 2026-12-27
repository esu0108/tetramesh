#include "tetramesh/constrained/kept_constraints.hpp"

#include <cstddef>

namespace tetramesh::constrained
{
    bool kept_constraints::would_lose_any( const delaunay::triangulation& tr, std::span<const index_t> region,
                                           std::span<const std::array<index_t, 4>> now ) const
    {
        support::edge_hash_set edges;
        support::face_hash_set faces;
        for ( const auto& v : now )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                faces.insert( support::sorted( support::inward_face( v, i ) ) );
                for ( std::size_t j = i + 1; j < 4; ++j ) edges.insert( support::edge_key( v[ i ], v[ j ] ) );
            }
        for ( const index_t t : region )
        {
            const auto& v = tr.tet( t ).v;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( const triple f = support::sorted( support::inward_face( v, i ) );
                     m_faces.contains( f ) && !faces.contains( f ) )
                    return true;
                for ( std::size_t j = i + 1; j < 4; ++j )
                    if ( has_edge( v[ i ], v[ j ] ) && !edges.contains( support::edge_key( v[ i ], v[ j ] ) ) )
                        return true;
            }
        }
        return false;
    }
} // namespace tetramesh::constrained
