#include "tetramesh/arrangement/connected_faces.hpp"

#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>

namespace tetramesh::arrangement
{
    std::vector<std::vector<index_t>> connected_faces( const std::vector<geometry::point3d>& points,
                                                       const std::vector<triple>& triangles,
                                                       const std::function<bool( index_t, index_t )>& is_same )
    {
        support::union_find sets( triangles.size() );
        edge_table( triangles )
            .for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() != 2 ) return;
                    const index_t a = uses[ 0 ].triangle, b = uses[ 1 ].triangle;
                    const bool same_orientation =
                        edge_of( triangles[ a ], uses[ 0 ].edge ) != edge_of( triangles[ b ], uses[ 1 ].edge );
                    if ( same_orientation && is_same( a, b ) ) sets.unite( a, b );
                } );

        std::vector<std::vector<index_t>> by_name( triangles.size() ), out;
        std::vector<double> area;
        for ( std::size_t t = 0; t < triangles.size(); ++t )
        {
            by_name[ sets.find( t ) ].push_back( static_cast<index_t>( t ) );
            const auto& [ a, b, c ] = triangles[ t ];
            area.push_back( geometry::length( geometry::triangle_normal( points[ a ], points[ b ], points[ c ] ) ) );
        }
        for ( auto& set : by_name )
        {
            if ( set.empty() ) continue;
            std::stable_sort( set.begin(), set.end(),
                              [ & ]( index_t a, index_t b )
                              {
                                  return area[ a ] > area[ b ];
                              } );
            out.push_back( std::move( set ) );
        }
        return out;
    }
} // namespace tetramesh::arrangement
