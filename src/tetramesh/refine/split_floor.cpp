#include "tetramesh/refine/split_floor.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <queue>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        constexpr std::size_t grain = 1024;

        // The neighbors of every vertex in the tetrahedra of the output.
        class vertex_neighbors
        {
        public:
            vertex_neighbors( const constrained_mesh& mesh, unsigned threads )
                : m_parts( support::map_chunks<part>( mesh.tr().store().size(), grain, threads,
                                                      [ & ]( std::size_t begin, std::size_t end )
                                                      {
                                                          return find( mesh, begin, end );
                                                      } ) )
            {
            }

            [[nodiscard]] std::span<const index_t> at( index_t v ) const
            {
                const part& p = m_parts[ v / grain ];
                const std::size_t k = v % grain;
                return std::span( p.neighbors ).subspan( p.start[ k ], p.start[ k + 1 ] - p.start[ k ] );
            }

        private:
            // Of `grain` consecutive vertices.
            struct part
            {
                std::vector<std::size_t> start; // per vertex: where its neighbors begin, and the end
                std::vector<index_t> neighbors;
            };

            static part find( const constrained_mesh& mesh, std::size_t begin, std::size_t end )
            {
                part p;
                std::vector<index_t> star, around;
                for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                {
                    p.start.push_back( p.neighbors.size() );
                    around.clear();
                    mesh.tr().star( v, star );
                    for ( const index_t t : star )
                        if ( mesh.is_tetrahedron( t ) )
                            for ( const index_t x : mesh.tr().tet( t ).v )
                                if ( x != v ) around.push_back( x );
                    std::sort( around.begin(), around.end() );
                    around.erase( std::unique( around.begin(), around.end() ), around.end() );
                    p.neighbors.insert( p.neighbors.end(), around.begin(), around.end() );
                }
                p.start.push_back( p.neighbors.size() );
                return p;
            }

            std::vector<part> m_parts;
        };
    } // namespace

    edge_floor split_floor::at( const vec& x, index_t t, const purpose& why ) const
    {
        const double h =
            m_size == nullptr ? infinity : std::min( why.size, m_size->graded( x, m_mesh.region_of( t ) ) );
        return edge_floor( m_global, m_local_factor, h ).with_local_scaled( why.ratio );
    }

    double split_floor::of_constraint( std::initializer_list<index_t> vertices, const purpose& why ) const
    {
        double feature_size = infinity;
        vec centroid{ 0, 0, 0 };
        for ( index_t v : vertices )
        {
            if ( has_local() ) feature_size = std::min( feature_size, m_feature_size[ v ] );
            centroid = add( centroid, scale( m_mesh.position( v ), 1.0 / static_cast<double>( vertices.size() ) ) );
        }
        return at( centroid, m_mesh.tr().incident_tetrahedron( *vertices.begin() ), why ).at( feature_size );
    }

    void split_floor::init_feature_size( const feature_field& field, unsigned threads )
    {
        const geometry::point_store& store = m_mesh.tr().store();
        m_feature_size.assign( store.size(), infinity );
        const auto directions = [ & ]( index_t v )
        {
            return meshed_directions::at_vertex( m_mesh, v );
        };
        const std::vector<double> input = field.at_input_vertices( directions, threads );
        // Dijkstra from all vertices.
        using entry = std::pair<double, index_t>;
        std::priority_queue<entry, std::vector<entry>, std::greater<entry>> queue;
        // Points added by the boundary recovery follow the input vertices.
        support::parallel_for( store.size(), grain, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                                       m_feature_size[ v ] = v < input.size() ? input[ v ]
                                                                              : field.at( m_mesh.position( v ),
                                                                                          infinity, directions( v ) );
                               } );
        for ( index_t v = 0; v < store.size(); ++v )
            if ( std::isfinite( m_feature_size[ v ] ) ) queue.push( { m_feature_size[ v ], v } );
        const vertex_neighbors neighbors( m_mesh, threads );
        while ( !queue.empty() )
        {
            const auto [ size, v ] = queue.top();
            queue.pop();
            if ( size > m_feature_size[ v ] ) continue;
            for ( const index_t u : neighbors.at( v ) )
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
        std::vector<double> renamed( m_mesh.tr().store().size(), infinity );
        for ( std::size_t v = 0; v < new_id.size() && v < m_feature_size.size(); ++v )
            if ( new_id[ v ] != invalid_index ) renamed[ new_id[ v ] ] = m_feature_size[ v ];
        m_feature_size = std::move( renamed );
    }
} // namespace tetramesh::refine
