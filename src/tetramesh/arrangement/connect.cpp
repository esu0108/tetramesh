#include "tetramesh/arrangement/connect.hpp"

#include "tetramesh/geometry/intersection.hpp"
#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::arrangement
{
    using geometry::bounding_box;
    using geometry::point3d;

    namespace
    {
        // Finds vertices by position.
        struct vertex_finder
        {
            std::vector<index_t> list;
            spatial::box_tree tree; // of the places in the list

            vertex_finder( const working_surface& s, std::vector<index_t> vertices ) : list( std::move( vertices ) )
            {
                std::sort( list.begin(), list.end() );
                list.erase( std::unique( list.begin(), list.end() ), list.end() );
                std::vector<bounding_box> boxes( list.size() );
                for ( std::size_t i = 0; i < list.size(); ++i ) boxes[ i ].include( s.points[ list[ i ] ] );
                std::vector<index_t> items( list.size() );
                std::iota( items.begin(), items.end(), index_t{ 0 } );
                tree = spatial::box_tree( std::move( items ), boxes );
            }

            template <class F>
            void for_each_in( const bounding_box& box, F&& f ) const
            {
                tree.traverse(
                    [ & ]( const bounding_box& b )
                    {
                        return b.overlaps( box );
                    },
                    [ & ]( index_t i )
                    {
                        f( list[ i ] );
                        return true;
                    } );
            }
        };

        // The vertices of edges with one triangle.
        std::vector<index_t> open_vertices( const edge_table& edges )
        {
            std::vector<index_t> out;
            edges.for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() != 1 ) return;
                    for ( const index_t v : support::edge_vertices( uses[ 0 ].key ) ) out.push_back( v );
                } );
            return out;
        }

        std::size_t apply( working_surface& s, support::union_find& merged )
        {
            std::vector<char> used( s.points.size(), 0 );
            for ( const triple& t : s.triangles )
                for ( const index_t v : t ) used[ v ] = 1;
            std::size_t count = 0;
            std::vector<index_t> new_id( s.points.size() );
            for ( std::size_t v = 0; v < new_id.size(); ++v )
            {
                new_id[ v ] = static_cast<index_t>( merged.find( v ) );
                if ( new_id[ v ] != v && used[ v ] ) ++count;
            }
            if ( count > 0 ) s.rename_vertices( new_id );
            return count;
        }
    } // namespace

    std::size_t merge_equal_vertices( working_surface& s )
    {
        support::union_find merged( s.points.size() );
        std::vector<index_t> order; // without NaN, which cannot be sorted
        for ( std::size_t v = 0; v < s.points.size(); ++v )
            if ( geometry::is_finite( s.points[ v ] ) ) order.push_back( static_cast<index_t>( v ) );
        std::sort( order.begin(), order.end(),
                   [ & ]( index_t a, index_t b )
                   {
                       return std::tie( s.points[ a ], a ) < std::tie( s.points[ b ], b );
                   } );
        for ( std::size_t i = 1; i < order.size(); ++i )
            if ( s.points[ order[ i ] ] == s.points[ order[ i - 1 ] ] ) merged.unite( order[ i ], order[ i - 1 ] );
        return apply( s, merged );
    }

    void align_coordinates( working_surface& s, double distance )
    {
        std::vector<index_t> vertices;
        for ( const triple& t : s.triangles ) vertices.insert( vertices.end(), t.begin(), t.end() );
        for ( std::size_t k = 0; k < 3; ++k )
        {
            std::sort( vertices.begin(), vertices.end(),
                       [ & ]( index_t a, index_t b )
                       {
                           return std::tie( s.points[ a ][ k ], a ) < std::tie( s.points[ b ][ k ], b );
                       } );
            for ( std::size_t i = 0; i < vertices.size(); )
            {
                const double first = s.points[ vertices[ i ] ][ k ];
                for ( ; i < vertices.size() && s.points[ vertices[ i ] ][ k ] <= first + distance; ++i )
                    s.points[ vertices[ i ] ][ k ] = first;
            }
        }
    }

    std::size_t merge_open_vertices( working_surface& s, double tolerance )
    {
        const edge_table edges( s.triangles );
        const vertex_finder open( s, open_vertices( edges ) );
        const double limit2 = tolerance * tolerance;
        std::vector<std::tuple<double, index_t, index_t>> pairs;
        for ( const index_t v : open.list )
        {
            bounding_box box;
            box.include( s.points[ v ] );
            open.for_each_in( box.widened( tolerance ),
                              [ & ]( index_t w )
                              {
                                  const double d2 = geometry::point_distance2( s.points[ v ], s.points[ w ] );
                                  if ( w > v && d2 <= limit2 && edges.at( support::edge_key( v, w ) ).empty() )
                                      pairs.push_back( { d2, v, w } );
                              } );
        }
        // The nearest first.
        std::sort( pairs.begin(), pairs.end() );
        support::union_find merged( s.points.size() );
        for ( const auto& [ d2, v, w ] : pairs )
        {
            const std::size_t a = merged.find( v ), b = merged.find( w );
            if ( geometry::point_distance2( s.points[ a ], s.points[ b ] ) <= limit2 ) merged.unite( a, b );
        }
        return apply( s, merged );
    }

    namespace
    {
        bool has_area( const working_surface& s, const triple& t )
        {
            return t[ 0 ] != t[ 1 ] && t[ 1 ] != t[ 2 ] && t[ 2 ] != t[ 0 ] &&
                   !geometry::collinear( s.points[ t[ 0 ] ], s.points[ t[ 1 ] ], s.points[ t[ 2 ] ] );
        }

        // Whether the surface is closed without the triangle and its copies: at most of its
        // edges, an even number of other triangles meet.
        bool is_closed_without( const working_surface& s, const edge_table& edges, const triple& t )
        {
            int closed = 0;
            for ( std::size_t i = 0; i < 3; ++i )
            {
                const auto [ a, b ] = edge_of( t, i );
                std::size_t others = 0;
                for ( const edge_table::use& u : edges.at( support::edge_key( a, b ) ) )
                    if ( support::sorted( s.triangles[ u.triangle ] ) != support::sorted( t ) ) ++others;
                if ( others > 0 && others % 2 == 0 ) ++closed;
            }
            return closed >= 2;
        }
    } // namespace

    std::size_t remove_invalid_triangles( working_surface& s, bool closed )
    {
        std::vector<char> removed( s.triangles.size(), 0 );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t ) removed[ t ] = !has_area( s, s.triangles[ t ] );
        std::size_t count = s.remove_triangles( removed );

        std::unordered_map<triple, std::vector<index_t>, support::triple_hash> copies;
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            copies[ support::sorted( s.triangles[ t ] ) ].push_back( static_cast<index_t>( t ) );
        if ( copies.size() == s.triangles.size() ) return count;
        const edge_table edges( s.triangles );
        removed.assign( s.triangles.size(), 0 );
        for ( const auto& [ key, list ] : copies )
        {
            if ( list.size() < 2 ) continue;
            for ( const index_t t : list ) removed[ t ] = 1;
            // The faces of two bodies that touch have opposite orientations.
            int net = 0;
            for ( const index_t t : list )
                net += support::oriented_key( s.triangles[ t ] ) == support::oriented_key( key ) ? 1 : -1;
            if ( !closed || net != 0 || !is_closed_without( s, edges, key ) ) removed[ list.front() ] = 0;
        }
        return count + s.remove_triangles( removed );
    }

    namespace
    {
        // Splits triangles at their open edges.
        class edge_splitter
        {
        public:
            edge_splitter( working_surface& s, double tolerance ) : m_surface( s ), m_tolerance( tolerance ) {}

            // At most one edge per triangle. Returns the number of splits.
            std::size_t run()
            {
                const edge_table edges( m_surface.triangles );
                const vertex_finder open( m_surface, open_vertices( edges ) );
                std::vector<char> split( m_surface.triangles.size(), 0 );
                std::size_t count = 0;
                edges.for_each(
                    [ & ]( std::span<const edge_table::use> uses )
                    {
                        const index_t t = uses[ 0 ].triangle;
                        if ( uses.size() != 1 || split[ t ] ) return;
                        const triple& corners = m_surface.triangles[ t ];
                        const triple rotated{ corners[ uses[ 0 ].edge ], corners[ ( uses[ 0 ].edge + 1 ) % 3 ],
                                              corners[ ( uses[ 0 ].edge + 2 ) % 3 ] };
                        const std::vector<index_t> at = vertices_on( rotated, open );
                        if ( at.empty() ) return;
                        split[ t ] = 1;
                        count += at.size();
                        replace( t, rotated, at );
                    } );
                return count;
            }

        private:
            // On the first edge of the triangle, in order; only those that leave triangles
            // of the same orientation.
            std::vector<index_t> vertices_on( const triple& t, const vertex_finder& open ) const
            {
                const auto& p = m_surface.points;
                const point3d &a = p[ t[ 0 ] ], &b = p[ t[ 1 ] ];
                const point3d ab = geometry::sub( b, a );
                bounding_box box;
                box.include( a );
                box.include( b );
                std::vector<std::pair<double, index_t>> found;
                open.for_each_in( box.widened( m_tolerance ),
                                  [ & ]( index_t v )
                                  {
                                      if ( v == t[ 0 ] || v == t[ 1 ] || v == t[ 2 ] ) return;
                                      const double along = geometry::dot( geometry::sub( p[ v ], a ), ab );
                                      if ( along > 0 && along < geometry::dot( ab, ab ) && is_on( p[ v ], a, b ) )
                                          found.push_back( { along, v } );
                                  } );
                std::sort( found.begin(), found.end() );
                const point3d normal = m_surface.normal( t );
                std::vector<index_t> out;
                index_t last = t[ 0 ];
                for ( const auto& [ along, v ] : found )
                {
                    if ( !keeps_side( { last, v, t[ 2 ] }, normal ) || !keeps_side( { v, t[ 1 ], t[ 2 ] }, normal ) )
                        continue;
                    out.push_back( v );
                    last = v;
                }
                return out;
            }

            bool is_on( const point3d& x, const point3d& a, const point3d& b ) const
            {
                if ( geometry::segments_intersect( x, x, a, b ) ) return true;
                const double limit2 = m_tolerance * m_tolerance;
                // Those next to an end belong to it.
                return m_tolerance > 0 && geometry::segment_distance2( x, a, b ) <= limit2 &&
                       geometry::point_distance2( x, a ) > limit2 && geometry::point_distance2( x, b ) > limit2;
            }

            bool keeps_side( const triple& t, const point3d& normal ) const
            {
                return has_area( m_surface, t ) && geometry::dot( m_surface.normal( t ), normal ) > 0;
            }

            void replace( index_t t, const triple& corners, const std::vector<index_t>& at )
            {
                const auto [ a, b, c ] = corners;
                m_surface.triangles[ t ] = { a, at.front(), c };
                for ( std::size_t i = 0; i < at.size(); ++i )
                    m_surface.add_part( t, { at[ i ], i + 1 < at.size() ? at[ i + 1 ] : b, c } );
                split_segment( a, b, at );
            }

            void split_segment( index_t a, index_t b, const std::vector<index_t>& at )
            {
                const auto found =
                    std::find_if( m_surface.segments.begin(), m_surface.segments.end(),
                                  [ & ]( const std::array<index_t, 2>& x )
                                  {
                                      return support::edge_key( x[ 0 ], x[ 1 ] ) == support::edge_key( a, b );
                                  } );
                if ( found == m_surface.segments.end() ) return;
                *found = { a, at.front() };
                for ( std::size_t i = 0; i < at.size(); ++i )
                    m_surface.segments.push_back( { at[ i ], i + 1 < at.size() ? at[ i + 1 ] : b } );
            }

            working_surface& m_surface;
            double m_tolerance;
        };
    } // namespace

    std::size_t split_open_edges( working_surface& s, double tolerance )
    {
        // The new edges can have vertices on them again.
        constexpr int max_rounds = 20;
        std::size_t count = 0;
        for ( int round = 0; round < max_rounds; ++round )
        {
            const std::size_t splits = edge_splitter( s, tolerance ).run();
            if ( splits == 0 ) break;
            count += splits;
        }
        return count;
    }

    join_counts join_edges( working_surface& s, double tolerance, bool closed )
    {
        join_counts counts;
        counts.removed_triangles += remove_invalid_triangles( s, closed ); // copies hide open edges
        if ( tolerance > 0 )
        {
            counts.merged_vertices = merge_open_vertices( s, tolerance );
            counts.removed_triangles += remove_invalid_triangles( s, closed ); // the merge makes thin ones collapse
        }
        counts.split_edges = split_open_edges( s, tolerance );
        counts.removed_triangles += remove_invalid_triangles( s, closed ); // the splits can make copies
        return counts;
    }

    void split_segments( working_surface& s, double tolerance )
    {
        if ( s.segments.empty() ) return;
        const edge_table edges( s.triangles );
        std::vector<index_t> vertices;
        for ( const triple& t : s.triangles ) vertices.insert( vertices.end(), t.begin(), t.end() );
        const vertex_finder finder( s, std::move( vertices ) );
        std::vector<std::array<index_t, 2>> out;
        for ( const auto& [ a, b ] : s.segments )
        {
            const point3d &pa = s.points[ a ], &pb = s.points[ b ];
            const point3d ab = geometry::sub( pb, pa );
            std::vector<std::pair<double, index_t>> chain{ { 0, a } };
            bounding_box box;
            box.include( pa );
            box.include( pb );
            if ( edges.at( support::edge_key( a, b ) ).empty() )
                finder.for_each_in( box.widened( tolerance ),
                                    [ & ]( index_t v )
                                    {
                                        const double along = geometry::dot( geometry::sub( s.points[ v ], pa ), ab );
                                        if ( v != a && v != b && along > 0 && along < geometry::dot( ab, ab ) &&
                                             geometry::segment_distance2( s.points[ v ], pa, pb ) <=
                                                 tolerance * tolerance )
                                            chain.push_back( { along, v } );
                                    } );
            std::sort( chain.begin(), chain.end() );
            for ( std::size_t i = 0; i < chain.size(); ++i )
                out.push_back( { chain[ i ].second, i + 1 < chain.size() ? chain[ i + 1 ].second : b } );
        }
        s.segments = std::move( out );
    }
} // namespace tetramesh::arrangement
