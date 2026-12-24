#include "tetramesh/surface/editable_surface.hpp"

#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/surface/triangle_conflict.hpp"

#include <algorithm>
#include <numeric>
#include <utility>

namespace tetramesh::surface
{
    using support::triple;

    namespace
    {
        bool contains( const triple& t, index_t v )
        {
            return support::place_of( t, v ) < 3;
        }
    } // namespace

    editable_surface::editable_surface( const surface_mesh_view& input )
        : m_points( geometry::to_points( input.coordinates ) ), m_triangles( input.triangles.size() / 3 ),
          m_triangles_at( m_points.size() ), m_segments( input.segments.size() / 2 )
    {
        for ( std::size_t t = 0; t < m_triangles.size(); ++t )
        {
            for ( std::size_t i = 0; i < 3; ++i )
            {
                m_triangles[ t ][ i ] = input.triangles[ 3 * t + i ];
                m_triangles_at[ m_triangles[ t ][ i ] ].push_back( static_cast<index_t>( t ) );
            }
            m_boxes.push_back( box_of( m_triangles[ t ] ) );
        }
        for ( std::size_t s = 0; s < m_segments.size(); ++s )
        {
            m_segments[ s ] = { input.segments[ 2 * s ], input.segments[ 2 * s + 1 ] };
            m_boxes.push_back( box_of( m_segments[ s ] ) );
        }
        for ( std::size_t v = 0; v < m_points.size(); ++v )
        {
            if ( !m_triangles_at[ v ].empty() ) continue;
            m_lone.push_back( static_cast<index_t>( v ) );
            m_boxes.push_back( box_of( std::array{ m_lone.back() } ) );
        }
        std::vector<index_t> items( m_boxes.size() );
        std::iota( items.begin(), items.end(), index_t{ 0 } );
        m_tree = spatial::box_tree( std::move( items ), m_boxes );
    }

    bool editable_surface::is_removed( index_t v ) const
    {
        return m_triangles_at[ v ].empty() && !std::ranges::binary_search( m_lone, v );
    }

    index_t editable_surface::neighbor( index_t t, index_t a, index_t b ) const
    {
        index_t other = invalid_index;
        for ( const index_t u : m_triangles_at[ a ] )
        {
            if ( u == t || !contains( m_triangles[ u ], b ) ) continue;
            if ( other != invalid_index ) return invalid_index;
            other = u;
        }
        return other;
    }

    std::vector<index_t> editable_surface::ring_of( index_t v, index_t first ) const
    {
        const std::vector<index_t>& around = m_triangles_at[ v ];
        std::vector<index_t> ring{ first };
        while ( ring.size() <= around.size() )
        {
            index_t next = invalid_index;
            for ( const index_t t : around )
            {
                const std::size_t i = support::place_of( m_triangles[ t ], v );
                if ( m_triangles[ t ][ ( i + 1 ) % 3 ] == ring.back() ) next = m_triangles[ t ][ ( i + 2 ) % 3 ];
            }
            if ( next == invalid_index ) return {};
            if ( next == first ) break;
            ring.push_back( next );
        }
        if ( ring.size() != around.size() ) return {};
        return ring;
    }

    bool editable_surface::has_edge( index_t a, index_t b ) const
    {
        return std::ranges::any_of( m_triangles_at[ a ],
                                    [ & ]( index_t t )
                                    {
                                        return contains( m_triangles[ t ], b );
                                    } );
    }

    bool editable_surface::has_face( index_t a, index_t b, index_t c ) const
    {
        return std::ranges::any_of( m_triangles_at[ a ],
                                    [ & ]( index_t t )
                                    {
                                        return contains( m_triangles[ t ], b ) && contains( m_triangles[ t ], c );
                                    } );
    }

    bool editable_surface::conflicts_with( const triple& t, std::size_t item, std::span<const index_t> ignored ) const
    {
        if ( item < m_triangles.size() )
            return m_triangles[ item ] != gone &&
                   std::ranges::find( ignored, static_cast<index_t>( item ) ) == ignored.end() &&
                   triangles_conflict( t, m_triangles[ item ], m_points );
        item -= m_triangles.size();
        if ( item < m_segments.size() ) return segment_conflicts( m_segments[ item ], t, m_points );
        return vertex_conflicts( m_lone[ item - m_segments.size() ], t, m_points );
    }

    bool editable_surface::has_conflicts( std::span<const index_t> old, std::span<const triple> now ) const
    {
        for ( std::size_t i = 0; i < now.size(); ++i )
        {
            const triple& t = now[ i ];
            if ( geometry::collinear( m_points[ t[ 0 ] ], m_points[ t[ 1 ] ], m_points[ t[ 2 ] ] ) ) return true;
            for ( std::size_t k = 0; k < i; ++k )
                if ( triangles_conflict( t, now[ k ], m_points ) ) return true;
            const geometry::bounding_box box = box_of( t );
            bool found = false;
            m_tree.traverse(
                [ & ]( const geometry::bounding_box& b )
                {
                    return b.overlaps( box );
                },
                [ & ]( index_t item )
                {
                    found = m_boxes[ item ].overlaps( box ) && conflicts_with( t, item, old );
                    return !found;
                } );
            if ( found ) return true;
        }
        return false;
    }

    void editable_surface::replace( std::span<const index_t> old, std::span<const triple> now )
    {
        for ( const index_t t : old )
        {
            for ( const index_t v : m_triangles[ t ] ) std::erase( m_triangles_at[ v ], t );
            m_triangles[ t ] = gone;
        }
        for ( std::size_t i = 0; i < now.size(); ++i )
        {
            const index_t t = old[ i ];
            m_triangles[ t ] = now[ i ];
            for ( const index_t v : now[ i ] ) m_triangles_at[ v ].push_back( t );
            m_boxes[ t ] = box_of( now[ i ] );
            m_tree.extend( t, m_boxes[ t ] );
        }
    }

    geometry::bounding_box editable_surface::box_of( std::span<const index_t> vertices ) const
    {
        geometry::bounding_box box;
        for ( const index_t v : vertices ) box.include( m_points[ v ] );
        return box;
    }
} // namespace tetramesh::surface
