#include "tetramesh/repair/fill_holes.hpp"

#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/surface/triangle_conflict.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace tetramesh::repair
{
    using geometry::bounding_box;

    namespace
    {
        // The loops of open edges, each vertex once per loop, in the direction of the
        // triangles that fill them.
        std::vector<std::vector<index_t>> open_loops( const working_surface& s, const edge_table& edges )
        {
            std::map<index_t, std::vector<index_t>> next;
            edges.for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() != 1 ) return;
                    const auto [ a, b ] = edge_of( s.triangles[ uses[ 0 ].triangle ], uses[ 0 ].edge );
                    next[ b ].push_back( a );
                } );
            std::vector<std::vector<index_t>> loops;
            for ( auto& [ first, ends ] : next )
                while ( !ends.empty() )
                {
                    std::vector<index_t> path{ first };
                    while ( true )
                    {
                        const auto step = next.find( path.back() );
                        if ( step == next.end() || step->second.empty() ) break;
                        const index_t v = step->second.back();
                        step->second.pop_back();
                        const auto seen = std::find( path.begin(), path.end(), v );
                        if ( seen == path.end() )
                        {
                            path.push_back( v );
                            continue;
                        }
                        loops.emplace_back( seen, path.end() );
                        path.erase( seen + 1, path.end() );
                    }
                }
            return loops;
        }

        // The triangulation of a loop with the smallest area, by dynamic programming over
        // the parts from vertex i to vertex j (Barequet and Sharir 1995).
        class loop_triangulation
        {
        public:
            loop_triangulation( const working_surface& s, const edge_table& edges, const std::vector<index_t>& loop )
                : m_surface( s ), m_edges( edges ), m_loop( loop ), m_size( loop.size() ), m_cost( m_size * m_size, 0 ),
                  m_middle( m_size * m_size, 0 )
            {
            }

            // Empty if there is none: every one needs an edge that the surface already has.
            std::vector<triple> run()
            {
                for ( std::size_t length = 2; length < m_size; ++length )
                    for ( std::size_t i = 0; i + length < m_size; ++i ) choose( i, i + length );
                std::vector<triple> out;
                if ( m_cost[ m_size - 1 ] == infinity ) return out;
                std::vector<std::pair<std::size_t, std::size_t>> parts{ { 0, m_size - 1 } };
                while ( !parts.empty() )
                {
                    const auto [ i, j ] = parts.back();
                    parts.pop_back();
                    if ( j - i < 2 ) continue;
                    const std::size_t k = m_middle[ i * m_size + j ];
                    out.push_back( { m_loop[ i ], m_loop[ k ], m_loop[ j ] } );
                    parts.push_back( { i, k } );
                    parts.push_back( { k, j } );
                }
                return out;
            }

        private:
            static constexpr double infinity = std::numeric_limits<double>::infinity();

            void choose( std::size_t i, std::size_t j )
            {
                double& best = m_cost[ i * m_size + j ];
                best = infinity;
                const bool is_side = i == 0 && j == m_size - 1;
                if ( !is_side && !m_edges.at( support::edge_key( m_loop[ i ], m_loop[ j ] ) ).empty() ) return;
                for ( std::size_t k = i + 1; k < j; ++k )
                {
                    const double parts = m_cost[ i * m_size + k ] + m_cost[ k * m_size + j ];
                    if ( parts >= best ) continue;
                    const double cost = parts + cost_of( { m_loop[ i ], m_loop[ k ], m_loop[ j ] } );
                    if ( cost >= best ) continue;
                    best = cost;
                    m_middle[ i * m_size + j ] = k;
                }
            }

            double cost_of( const triple& t ) const
            {
                const auto& p = m_surface.points;
                if ( geometry::collinear( p[ t[ 0 ] ], p[ t[ 1 ] ], p[ t[ 2 ] ] ) ) return infinity;
                // Short edges where the area is the same, as in a plane.
                constexpr double edge_weight = 1e-4;
                double edges2 = 0;
                for ( std::size_t i = 0; i < 3; ++i )
                    edges2 += geometry::point_distance2( p[ t[ i ] ], p[ t[ ( i + 1 ) % 3 ] ] );
                return 0.5 * geometry::length( m_surface.normal( t ) ) + edge_weight * edges2;
            }

            const working_surface& m_surface;
            const edge_table& m_edges;
            const std::vector<index_t>& m_loop;
            std::size_t m_size;
            std::vector<double> m_cost;
            std::vector<std::size_t> m_middle;
        };

        // Cuts large loops in two at a short chord: the time of the triangulation grows with
        // the third power of the size.
        void add_parts( const working_surface& s, const edge_table& edges, std::vector<index_t> loop,
                        std::vector<std::vector<index_t>>& parts )
        {
            constexpr std::size_t largest = 300;
            const std::size_t n = loop.size();
            std::size_t first = 0, last = 0;
            double shortest = std::numeric_limits<double>::infinity();
            for ( std::size_t i = 0; n > largest && i < n; ++i )
                for ( std::size_t j = i + n / 4; j < n && j - i <= n - n / 4; ++j )
                {
                    const double d2 = geometry::point_distance2( s.points[ loop[ i ] ], s.points[ loop[ j ] ] );
                    if ( d2 >= shortest || !edges.at( support::edge_key( loop[ i ], loop[ j ] ) ).empty() ) continue;
                    shortest = d2;
                    first = i;
                    last = j;
                }
            if ( first == last )
            {
                parts.push_back( std::move( loop ) );
                return;
            }
            const auto at = [ & ]( std::size_t i )
            {
                return loop.begin() + static_cast<std::ptrdiff_t>( i );
            };
            std::vector<index_t> inner( at( first ), at( last + 1 ) ), outer( at( last ), loop.end() );
            outer.insert( outer.end(), loop.begin(), at( first + 1 ) );
            add_parts( s, edges, std::move( inner ), parts );
            add_parts( s, edges, std::move( outer ), parts );
        }

        // Empty if there is none.
        std::vector<triple> triangulate( const working_surface& s, const edge_table& edges,
                                         const std::vector<index_t>& loop )
        {
            std::vector<std::vector<index_t>> parts;
            add_parts( s, edges, loop, parts );
            std::vector<triple> out;
            for ( const auto& part : parts )
            {
                const std::vector<triple> added = loop_triangulation( s, edges, part ).run();
                if ( added.empty() ) return {};
                out.insert( out.end(), added.begin(), added.end() );
            }
            return out;
        }

        // The triangles of the surface, to test new ones against.
        class conflict_finder
        {
        public:
            explicit conflict_finder( const working_surface& s ) : m_surface( s ), m_count( s.triangles.size() )
            {
                std::vector<bounding_box> boxes( m_count );
                for ( std::size_t t = 0; t < m_count; ++t ) boxes[ t ] = s.box_of( s.triangles[ t ] );
                std::vector<index_t> items( m_count );
                std::iota( items.begin(), items.end(), index_t{ 0 } );
                m_tree = spatial::box_tree( std::move( items ), boxes );
            }

            [[nodiscard]] bool conflict( const std::vector<triple>& added ) const
            {
                for ( std::size_t i = 0; i < added.size(); ++i )
                {
                    if ( meets_surface( added[ i ] ) ) return true;
                    for ( std::size_t j = 0; j < i; ++j )
                        if ( meet( added[ i ], added[ j ] ) ) return true;
                }
                return false;
            }

        private:
            [[nodiscard]] bool meet( const triple& a, const triple& b ) const
            {
                return m_surface.box_of( a ).overlaps( m_surface.box_of( b ) ) &&
                       ( support::sorted( a ) == support::sorted( b ) ||
                         surface::triangles_conflict( a, b, m_surface.points ) );
            }

            [[nodiscard]] bool meets_surface( const triple& t ) const
            {
                const bounding_box box = m_surface.box_of( t );
                bool found = false;
                m_tree.traverse(
                    [ & ]( const bounding_box& b )
                    {
                        return b.overlaps( box );
                    },
                    [ & ]( index_t i )
                    {
                        const triple& other = m_surface.triangles[ i ];
                        found = meet( t, other );
                        return !found;
                    } );
                // Those of holes filled before.
                for ( std::size_t i = m_count; i < m_surface.triangles.size() && !found; ++i )
                    found = meet( t, m_surface.triangles[ i ] );
                return found;
            }

            const working_surface& m_surface;
            std::size_t m_count; // in the tree
            spatial::box_tree m_tree;
        };
    } // namespace

    hole_counts fill_holes( working_surface& s, std::int32_t surface_id, bool may_meet )
    {
        hole_counts counts;
        const edge_table edges( s.triangles );
        const auto loops = open_loops( s, edges );
        if ( loops.empty() ) return counts;
        if ( surface_id != 0 && s.surface_ids.empty() ) s.surface_ids.assign( s.triangles.size(), 0 );
        const conflict_finder finder( s );
        for ( const auto& loop : loops )
        {
            const std::vector<triple> added = triangulate( s, edges, loop );
            if ( added.empty() || ( !may_meet && finder.conflict( added ) ) )
            {
                ++counts.left;
                continue;
            }
            for ( const triple& t : added ) s.add_triangle( t, surface_id, invalid_index );
            ++counts.filled;
        }
        return counts;
    }
} // namespace tetramesh::repair
