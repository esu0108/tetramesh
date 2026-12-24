#include "tetramesh/repair/intersections.hpp"

#include "tetramesh/geometry/intersection.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/repair/split_triangle.hpp"
#include "tetramesh/repair/vertex_pool.hpp"
#include "tetramesh/repair/winding_number.hpp"
#include "tetramesh/spatial/overlapping_pairs.hpp"
#include "tetramesh/support/union_find.hpp"
#include "tetramesh/surface/triangle_conflict.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <span>
#include <utility>

namespace tetramesh::repair
{
    using geometry::bounding_box;
    using geometry::point3d;
    using spatial::index_pair;
    using support::edge_key;

    namespace
    {
        // The points and segments that split each triangle.
        class constraint_finder
        {
        public:
            constraint_finder( working_surface& s, vertex_pool& pool )
                : m_surface( s ), m_pool( pool ), m_segments( s.triangles.size() )
            {
            }

            void add( index_t t, index_t other )
            {
                const triple a = m_surface.triangles[ t ], b = m_surface.triangles[ other ];
                if ( coplanar( a, b ) )
                {
                    add_edges( t, a, b );
                    add_edges( other, b, a );
                    return;
                }
                std::vector<index_t> ends;
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    add_common_points( edge_of( a, i ), b, ends );
                    add_common_points( edge_of( b, i ), a, ends );
                }
                if ( ends.empty() ) return;
                const index_pair common = farthest( ends );
                m_segments[ t ].push_back( common );
                m_segments[ other ].push_back( common );
            }

            // Equal ends: a point.
            [[nodiscard]] const std::vector<index_pair>& of( std::size_t t ) const { return m_segments[ t ]; }

        private:
            [[nodiscard]] const point3d& at( index_t v ) const { return m_surface.points[ v ]; }

            [[nodiscard]] geometry::sign side( const triple& t, index_t v ) const
            {
                return geometry::orient3d( at( t[ 0 ] ), at( t[ 1 ] ), at( t[ 2 ] ), at( v ) );
            }

            [[nodiscard]] bool coplanar( const triple& a, const triple& b ) const
            {
                return std::all_of( b.begin(), b.end(),
                                    [ & ]( index_t v )
                                    {
                                        return side( a, v ) == geometry::sign::zero;
                                    } );
            }

            // The parts of the edges of b in the coplanar triangle a.
            void add_edges( index_t t, const triple& a, const triple& b )
            {
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    std::vector<index_t> ends;
                    add_common_points( edge_of( b, i ), a, ends );
                    if ( !ends.empty() ) m_segments[ t ].push_back( farthest( ends ) );
                }
            }

            // The ends of what an edge and a triangle have in common.
            void add_common_points( const index_pair& e, const triple& t, std::vector<index_t>& out )
            {
                if ( !geometry::segment_intersects_triangle( at( e[ 0 ] ), at( e[ 1 ] ), at( t[ 0 ] ), at( t[ 1 ] ),
                                                             at( t[ 2 ] ) ) )
                    return;
                const auto s0 = side( t, e[ 0 ] ), s1 = side( t, e[ 1 ] );
                if ( s0 != geometry::sign::zero && s1 != geometry::sign::zero )
                {
                    out.push_back( crossing( e, t ) );
                    return;
                }
                for ( const index_t v : e )
                    if ( geometry::segment_intersects_triangle( at( v ), at( v ), at( t[ 0 ] ), at( t[ 1 ] ),
                                                                at( t[ 2 ] ) ) )
                        out.push_back( v );
                if ( s0 != s1 ) return;
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const index_pair side_of_t = edge_of( t, i );
                    if ( geometry::segments_intersect( at( e[ 0 ] ), at( e[ 1 ] ), at( side_of_t[ 0 ] ),
                                                       at( side_of_t[ 1 ] ) ) )
                        add_crossing( e, side_of_t, out );
                }
            }

            // Of the edge and the plane of the triangle. The corners are sorted, to get the same
            // point for all triangles at the edge.
            index_t crossing( index_pair e, triple t )
            {
                std::sort( e.begin(), e.end() );
                t = support::sorted( t );
                const point3d &a = at( e[ 0 ] ), &b = at( e[ 1 ] ), &o = at( t[ 0 ] );
                const point3d n = geometry::triangle_normal( o, at( t[ 1 ] ), at( t[ 2 ] ) );
                const double ha = geometry::dot( n, geometry::sub( a, o ) ),
                             hb = geometry::dot( n, geometry::sub( b, o ) );
                const double share = ha == hb ? 0.5 : std::clamp( ha / ( ha - hb ), 0.0, 1.0 );
                point3d p = geometry::add( a, geometry::scale( geometry::sub( b, a ), share ) );
                // Not rounded where the edge or the plane is along an axis.
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    if ( at( t[ 0 ] )[ k ] == at( t[ 1 ] )[ k ] && at( t[ 0 ] )[ k ] == at( t[ 2 ] )[ k ] )
                        p[ k ] = o[ k ];
                    if ( a[ k ] == b[ k ] ) p[ k ] = a[ k ];
                }
                return m_pool.add( p );
            }

            void add_crossing( index_pair e, index_pair f, std::vector<index_t>& out )
            {
                std::sort( e.begin(), e.end() );
                std::sort( f.begin(), f.end() );
                if ( f < e ) std::swap( e, f );
                const point3d &a = at( e[ 0 ] ), &c = at( f[ 0 ] );
                const point3d ab = geometry::sub( at( e[ 1 ] ), a ), cd = geometry::sub( at( f[ 1 ] ), c );
                const point3d n = geometry::cross( ab, cd );
                const double nn = geometry::dot( n, n );
                if ( nn == 0 ) // parallel: the ends of f on e
                {
                    for ( const index_t v : f )
                        if ( geometry::segments_intersect( at( v ), at( v ), a, at( e[ 1 ] ) ) ) out.push_back( v );
                    return;
                }
                const double share =
                    std::clamp( geometry::dot( geometry::cross( geometry::sub( c, a ), cd ), n ) / nn, 0.0, 1.0 );
                point3d p = geometry::add( a, geometry::scale( ab, share ) );
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    if ( cd[ k ] == 0 ) p[ k ] = c[ k ];
                    if ( ab[ k ] == 0 ) p[ k ] = a[ k ];
                }
                out.push_back( m_pool.add( p ) );
            }

            [[nodiscard]] index_pair farthest( const std::vector<index_t>& points ) const
            {
                index_pair best{ points[ 0 ], points[ 0 ] };
                double best2 = 0;
                for ( const index_t u : points )
                    for ( const index_t w : points )
                    {
                        const double d2 = geometry::point_distance2( at( u ), at( w ) );
                        if ( d2 <= best2 ) continue;
                        best2 = d2;
                        best = { std::min( u, w ), std::max( u, w ) };
                    }
                return best;
            }

            working_surface& m_surface;
            vertex_pool& m_pool;
            std::vector<std::vector<index_pair>> m_segments;
        };

        std::vector<index_t> vertices_of( const working_surface& s )
        {
            std::vector<index_t> out;
            for ( const triple& t : s.triangles ) out.insert( out.end(), t.begin(), t.end() );
            std::sort( out.begin(), out.end() );
            out.erase( std::unique( out.begin(), out.end() ), out.end() );
            return out;
        }

        void split_at( working_surface& s, const std::vector<index_pair>& pairs, double distance,
                       std::vector<char>& marked )
        {
            vertex_pool pool( s.points, vertices_of( s ), distance );
            constraint_finder constraints( s, pool );
            for ( const auto& [ t, other ] : pairs ) constraints.add( t, other );
            const std::size_t count = s.triangles.size();
            for ( std::size_t t = 0; t < count; ++t )
            {
                const auto& segments = constraints.of( t );
                if ( segments.empty() ) continue;
                const auto parts = split_triangle( s.points, pool, s.triangles[ t ], segments );
                if ( !parts ) continue; // its pairs stay, for the next round
                const std::int32_t id = s.surface_ids.empty() ? 0 : s.surface_ids[ t ];
                const index_t source = s.sources[ t ];
                s.triangles[ t ] = parts->front();
                for ( const triple& part : std::span( *parts ).subspan( 1 ) )
                {
                    s.add_triangle( part, id, source );
                    marked.push_back( char{ marked[ t ] } );
                }
            }
        }
    } // namespace

    std::vector<index_pair> find_intersections( const working_surface& s, unsigned threads )
    {
        std::vector<bounding_box> boxes( s.triangles.size() );
        for ( std::size_t t = 0; t < boxes.size(); ++t ) boxes[ t ] = s.box_of( s.triangles[ t ] );
        return spatial::overlapping_pairs( boxes, threads,
                                           [ & ]( index_t t, index_t other )
                                           {
                                               return surface::triangles_conflict( s.triangles[ t ],
                                                                                   s.triangles[ other ], s.points );
                                           } );
    }

    std::vector<char> pieces_with_contact( const working_surface& s, const std::vector<index_t>& triangles )
    {
        support::union_find pieces = connected_pieces( s );
        std::vector<char> has_contact( s.points.size(), 0 );
        for ( const index_t t : triangles ) has_contact[ pieces.find( s.triangles[ t ][ 0 ] ) ] = 1;
        edge_table( s.triangles )
            .for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() > 2 ) has_contact[ pieces.find( s.triangles[ uses[ 0 ].triangle ][ 0 ] ) ] = 1;
                } );
        std::vector<char> out( s.triangles.size() );
        for ( std::size_t t = 0; t < out.size(); ++t ) out[ t ] = has_contact[ pieces.find( s.triangles[ t ][ 0 ] ) ];
        return out;
    }

    std::size_t split_intersections( working_surface& s, std::vector<index_pair> pairs, double distance,
                                     std::vector<char>& marked, unsigned threads )
    {
        constexpr int max_rounds = 8;
        for ( int round = 0; round < max_rounds && !pairs.empty(); ++round )
        {
            split_at( s, pairs, distance, marked );
            pairs = find_intersections( s, threads );
        }
        return pairs.size();
    }

    namespace
    {
        // Finds which triangles are on the boundary of the space enclosed.
        class boundary_finder
        {
        public:
            boundary_finder( const working_surface& s, const std::vector<char>& marked ) : m_surface( s )
            {
                merge_copies( marked );
                find_parts();
            }

            enum class side : std::uint8_t
            {
                none,
                behind, ///< the space enclosed is where the normal comes from
                ahead
            };
            struct face
            {
                std::vector<index_t> copies; // triangles with the same vertices
                int net = 0;                 // those with the orientation of the first, less the others
                side enclosed = side::none;
            };

            [[nodiscard]] std::vector<face> run() &&
            {
                const winding_number winding( m_surface.points, m_triangles, m_net );
                for ( std::size_t f = 0; f < m_faces.size(); ++f )
                    if ( m_parts.find( f ) == f ) m_faces[ f ].enclosed = enclosed_side( f, winding );
                for ( std::size_t f = 0; f < m_faces.size(); ++f )
                    m_faces[ f ].enclosed = m_faces[ m_parts.find( f ) ].enclosed;
                return std::move( m_faces );
            }

        private:
            void merge_copies( const std::vector<char>& marked )
            {
                std::map<triple, face> faces;
                for ( std::size_t t = 0; t < marked.size(); ++t )
                {
                    if ( !marked[ t ] ) continue;
                    const triple& corners = m_surface.triangles[ t ];
                    face& f = faces[ support::sorted( corners ) ];
                    f.copies.push_back( static_cast<index_t>( t ) );
                    const triple& first = m_surface.triangles[ f.copies.front() ];
                    f.net += support::oriented_key( corners ) == support::oriented_key( first ) ? 1 : -1;
                }
                for ( auto& [ key, f ] : faces )
                {
                    m_triangles.push_back( m_surface.triangles[ f.copies.front() ] );
                    m_net.push_back( f.net );
                    m_faces.push_back( std::move( f ) );
                }
            }

            // Faces connected by edges of exactly two faces have the same spaces on their sides.
            void find_parts()
            {
                m_parts = support::union_find( m_faces.size() );
                edge_table( m_triangles )
                    .for_each(
                        [ & ]( std::span<const edge_table::use> uses )
                        {
                            if ( uses.size() != 2 ) return;
                            const index_t a = uses[ 0 ].triangle, b = uses[ 1 ].triangle;
                            const bool same_orientation = edge_of( m_triangles[ a ], uses[ 0 ].edge ) !=
                                                          edge_of( m_triangles[ b ], uses[ 1 ].edge );
                            if ( same_orientation && m_net[ a ] == m_net[ b ] ) m_parts.unite( a, b );
                        } );
                m_largest.resize( m_faces.size() );
                std::iota( m_largest.begin(), m_largest.end(), std::size_t{ 0 } );
                const auto area = [ this ]( std::size_t f )
                {
                    return geometry::length( m_surface.normal( m_triangles[ f ] ) );
                };
                for ( std::size_t f = 0; f < m_faces.size(); ++f )
                {
                    std::size_t& largest = m_largest[ m_parts.find( f ) ];
                    if ( area( f ) > area( largest ) ) largest = f;
                }
            }

            // From the center of the largest face, where rounding matters least. The face
            // itself counts half there.
            [[nodiscard]] side enclosed_side( std::size_t part, const winding_number& winding ) const
            {
                const std::size_t f = m_largest[ part ];
                const auto& [ a, b, c ] = m_triangles[ f ];
                const auto& points = m_surface.points;
                const point3d center =
                    geometry::scale( geometry::add( points[ a ], geometry::add( points[ b ], points[ c ] ) ), 1.0 / 3 );
                const double others = winding.at( center, f ), half = 0.5 * m_net[ f ];
                const bool behind = std::lround( others + half ) > 0, ahead = std::lround( others - half ) > 0;
                if ( behind == ahead ) return side::none;
                return behind ? side::behind : side::ahead;
            }

            const working_surface& m_surface;
            std::vector<face> m_faces;
            // Per face.
            std::vector<triple> m_triangles;
            std::vector<int> m_net;
            support::union_find m_parts;
            std::vector<std::size_t> m_largest; // of a part, at its name
        };
    } // namespace

    void keep_boundary( working_surface& s, const std::vector<char>& marked )
    {
        std::vector<char> removed = marked;
        for ( const auto& f : boundary_finder( s, marked ).run() )
        {
            if ( f.enclosed == boundary_finder::side::none ) continue;
            const index_t t = f.copies.front();
            removed[ t ] = 0;
            if ( f.enclosed == boundary_finder::side::ahead ) std::swap( s.triangles[ t ][ 1 ], s.triangles[ t ][ 2 ] );
        }
        s.remove_triangles( removed );
    }
} // namespace tetramesh::repair
