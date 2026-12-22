#include "tetramesh/refine/split_floor.hpp"

#include <tetramesh/sizing.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
    } // namespace

    double split_floor::local_cap( const vec& x, index_t t ) const
    {
        if ( m_size == nullptr ) return infinity;
        const double h = evaluate_size( *m_size, x, m_mesh.region[ t ] );
        return h > 0 && std::isfinite( h ) ? size_floor_ratio * h : infinity;
    }

    double split_floor::at( std::initializer_list<index_t> vertices, double ratio ) const
    {
        if ( !has_local() ) return m_global;
        double smallest = infinity;
        vec centroid{ 0, 0, 0 };
        for ( index_t v : vertices )
        {
            smallest = std::min( smallest, m_feature_size[ v ] );
            centroid = add( centroid, scale( m_mesh.position( v ), 1.0 / static_cast<double>( vertices.size() ) ) );
        }
        const index_t t = m_mesh.tr.incident_tetrahedron( *vertices.begin() );
        return std::max( m_global, ratio * std::min( m_local_factor * smallest, local_cap( centroid, t ) ) );
    }

    void split_floor::init_feature_size( const feature_field& field, unsigned threads )
    {
        const geometry::point_store& store = m_mesh.tr.store();
        m_feature_size.assign( store.size(), infinity );
        const std::vector<double> input = field.at_input_vertices( threads );
        // Dijkstra from all vertices.
        using entry = std::pair<double, index_t>;
        std::priority_queue<entry, std::vector<entry>, std::greater<entry>> queue;
        for ( index_t v = 0; v < store.size(); ++v )
        {
            // Else a point added by the boundary recovery.
            const double s = v < input.size() ? input[ v ] : field.at( m_mesh.position( v ), infinity );
            if ( !std::isfinite( s ) ) continue;
            m_feature_size[ v ] = s;
            queue.push( { s, v } );
        }
        std::vector<index_t> around;
        while ( !queue.empty() )
        {
            const auto [ size, v ] = queue.top();
            queue.pop();
            if ( size > m_feature_size[ v ] ) continue;
            m_mesh.tr.neighbors( v, around );
            for ( const index_t u : around )
            {
                const double via_v = size + length( sub( m_mesh.position( u ), m_mesh.position( v ) ) );
                if ( via_v < m_feature_size[ u ] )
                {
                    m_feature_size[ u ] = via_v;
                    queue.push( { via_v, u } );
                }
            }
        }
    }

    void split_floor::rename_vertices( const std::vector<index_t>& new_id )
    {
        std::vector<double> renamed( m_mesh.tr.store().size(), infinity );
        for ( std::size_t v = 0; v < new_id.size() && v < m_feature_size.size(); ++v )
            if ( new_id[ v ] != invalid_index ) renamed[ new_id[ v ] ] = m_feature_size[ v ];
        m_feature_size = std::move( renamed );
    }
} // namespace tetramesh::refine
