#include "tetramesh/refine/input_facets.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    input_facets::input_facets( const geometry::point_store& store, std::span<const index_t> triangles,
                                std::span<const index_t> triangle_facets, const feature_field& field )
        : m_store( store ), m_triangles( triangles ), m_triangle_facets( triangle_facets ), m_field( field ),
          m_several( triangle_facets.size(), 0 )
    {
        std::vector<char> seen( triangle_facets.size(), 0 );
        for ( std::size_t t = 0; t < triangle_facets.size(); ++t )
        {
            const index_t facet = triangle_facets[ t ];
            if ( seen[ facet ] )
            {
                m_several[ facet ] = 1;
                m_grouped = true;
            }
            seen[ facet ] = 1;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const auto key = edge_key( triangles[ 3 * t + k ], triangles[ 3 * t + ( k + 1 ) % 3 ] );
                const auto [ it, fresh ] = m_borders.emplace( key, std::array<index_t, 2>{ facet, invalid_index } );
                if ( !fresh ) it->second[ 1 ] = facet;
            }
        }
    }

    bool input_facets::borders( index_t facet, const input_segment& segment ) const
    {
        if ( m_triangle_facets.empty() )
        {
            const auto triangle = m_triangles.subspan( 3 * std::size_t{ facet }, 3 );
            const auto has = [ & ]( index_t v )
            {
                return std::find( triangle.begin(), triangle.end(), v ) != triangle.end();
            };
            return has( segment[ 0 ] ) && has( segment[ 1 ] );
        }
        const auto it = m_borders.find( edge_key( segment[ 0 ], segment[ 1 ] ) );
        return it != m_borders.end() && ( it->second[ 0 ] == facet || it->second[ 1 ] == facet );
    }

    index_t input_facets::nearest_triangle( index_t facet, const vec& x ) const
    {
        if ( !several_triangles( facet ) ) return facet;
        const index_t nearest =
            m_field.nearest_triangle( x,
                                      [ & ]( index_t t )
                                      {
                                          return t < m_triangle_facets.size() && m_triangle_facets[ t ] == facet;
                                      } );
        return nearest == invalid_index ? facet : nearest;
    }

    facet_position input_facets::locate( index_t facet, const vec& x ) const
    {
        const auto triangle = m_triangles.subspan( 3 * std::size_t{ nearest_triangle( facet, x ) }, 3 );
        facet_position at{ { triangle[ 0 ], triangle[ 1 ], triangle[ 2 ] } };
        const triangle_chart chart( position( triangle[ 0 ] ), position( triangle[ 1 ] ), position( triangle[ 2 ] ) );
        at.parameters = chart.project( x );
        const auto& [ t, s ] = at.parameters;
        if ( !several_triangles( facet ) )
        {
            at.inside = t > 0 && s > 0 && t + s < 1;
            return at;
        }
        pull_inside( at.parameters );
        at.inside = t >= 0 && s >= 0 && t + s <= 1;
        return at;
    }
} // namespace tetramesh::refine
