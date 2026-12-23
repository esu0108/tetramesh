#include "tetramesh/repair/pieces.hpp"

#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::repair
{
    namespace
    {
        double area( const working_surface& s, std::size_t t )
        {
            return 0.5 * geometry::length( s.normal( s.triangles[ t ] ) );
        }

        // Marks one part per edge of three or more triangles. Returns the number of parts.
        std::size_t mark_flaps( const working_surface& s, std::vector<char>& removed )
        {
            const edge_table edges( s.triangles );
            support::union_find parts( s.triangles.size() );
            edges.for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() == 2 ) parts.unite( uses[ 0 ].triangle, uses[ 1 ].triangle );
                } );
            std::vector<double> part_area( s.triangles.size(), 0 );
            for ( std::size_t t = 0; t < s.triangles.size(); ++t ) part_area[ parts.find( t ) ] += area( s, t );
            std::vector<char> is_open( s.triangles.size(), 0 );
            edges.for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    if ( uses.size() == 1 ) is_open[ parts.find( uses[ 0 ].triangle ) ] = 1;
                } );
            std::vector<char> is_flap( s.triangles.size(), 0 );
            edges.for_each(
                [ & ]( std::span<const edge_table::use> uses )
                {
                    // An even number can be bodies that touch.
                    if ( uses.size() < 3 || uses.size() % 2 == 0 ) return;
                    std::size_t smallest = parts.find( uses[ 0 ].triangle );
                    for ( const edge_table::use& u : uses )
                    {
                        const std::size_t part = parts.find( u.triangle );
                        if ( part_area[ part ] < part_area[ smallest ] ) smallest = part;
                    }
                    if ( is_open[ smallest ] ) is_flap[ smallest ] = 1;
                } );
            removed.assign( s.triangles.size(), 0 );
            for ( std::size_t t = 0; t < s.triangles.size(); ++t ) removed[ t ] = is_flap[ parts.find( t ) ];
            return static_cast<std::size_t>( std::count( is_flap.begin(), is_flap.end(), 1 ) );
        }
    } // namespace

    std::size_t remove_flaps( working_surface& s )
    {
        std::size_t count = 0;
        std::vector<char> removed;
        while ( const std::size_t flaps = mark_flaps( s, removed ) )
        {
            count += flaps;
            s.remove_triangles( removed );
        }
        return count;
    }

    std::size_t remove_small_pieces( working_surface& s, double size )
    {
        support::union_find pieces = connected_pieces( s );
        std::unordered_map<std::size_t, geometry::bounding_box> boxes;
        for ( const triple& t : s.triangles ) boxes[ pieces.find( t[ 0 ] ) ].include( s.box_of( t ) );
        const auto is_small = [ & ]( const geometry::bounding_box& box )
        {
            return geometry::point_distance2( box.lo, box.hi ) < size * size;
        };
        std::vector<char> removed( s.triangles.size(), 0 );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            removed[ t ] = is_small( boxes[ pieces.find( s.triangles[ t ][ 0 ] ) ] );
        s.remove_triangles( removed );
        return static_cast<std::size_t>( std::count_if( boxes.begin(), boxes.end(),
                                                        [ & ]( const auto& b )
                                                        {
                                                            return is_small( b.second );
                                                        } ) );
    }

    std::size_t orient( working_surface& s )
    {
        // Per triangle, the neighbors and whether they need the opposite orientation.
        const edge_table edges( s.triangles );
        std::vector<char> visited( s.triangles.size(), 0 ), flip( s.triangles.size(), 0 );
        std::vector<index_t> part;
        std::size_t count = 0;
        for ( std::size_t first = 0; first < s.triangles.size(); ++first )
        {
            if ( visited[ first ] ) continue;
            part.assign( 1, static_cast<index_t>( first ) );
            visited[ first ] = 1;
            double kept_area = 0, flipped_area = 0;
            for ( std::size_t i = 0; i < part.size(); ++i )
            {
                const index_t t = part[ i ];
                ( flip[ t ] ? flipped_area : kept_area ) += area( s, t );
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const auto edge = edge_of( s.triangles[ t ], k );
                    const auto uses = edges.at( support::edge_key( edge[ 0 ], edge[ 1 ] ) );
                    if ( uses.size() != 2 ) continue;
                    const edge_table::use& other = uses[ uses[ 0 ].triangle == t ? 1 : 0 ];
                    if ( visited[ other.triangle ] ) continue;
                    visited[ other.triangle ] = 1;
                    const bool same_direction = edge_of( s.triangles[ other.triangle ], other.edge ) == edge;
                    flip[ other.triangle ] = same_direction ? !flip[ t ] : flip[ t ];
                    part.push_back( other.triangle );
                }
            }
            const char flipped = flipped_area <= kept_area ? 1 : 0;
            for ( const index_t t : part )
            {
                if ( flip[ t ] != flipped ) continue;
                std::swap( s.triangles[ t ][ 1 ], s.triangles[ t ][ 2 ] );
                ++count;
            }
        }
        return count;
    }

    void find_bodies( working_surface& s )
    {
        support::union_find pieces = connected_pieces( s );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            s.bodies[ t ] = static_cast<index_t>( pieces.find( s.triangles[ t ][ 0 ] ) );
    }

    namespace
    {
        bool is_closed( const working_surface& s, const std::vector<index_t>& body )
        {
            std::vector<triple> triangles;
            for ( const index_t t : body )
            {
                const auto& [ a, b, c ] = s.triangles[ t ];
                if ( a == b || b == c || c == a || geometry::collinear( s.points[ a ], s.points[ b ], s.points[ c ] ) )
                    return false;
                triangles.push_back( s.triangles[ t ] );
            }
            bool closed = true;
            edge_table( triangles )
                .for_each(
                    [ & ]( std::span<const edge_table::use> uses )
                    {
                        closed = closed && uses.size() == 2 &&
                                 edge_of( triangles[ uses[ 0 ].triangle ], uses[ 0 ].edge ) !=
                                     edge_of( triangles[ uses[ 1 ].triangle ], uses[ 1 ].edge );
                    } );
            return closed;
        }
    } // namespace

    working_surface take_closed_bodies( working_surface& s )
    {
        std::unordered_map<index_t, std::vector<index_t>> bodies;
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            bodies[ s.bodies[ t ] ].push_back( static_cast<index_t>( t ) );
        std::vector<char> closed( s.triangles.size(), 0 ), open( s.triangles.size(), 1 );
        for ( const auto& [ body, list ] : bodies )
        {
            if ( list.size() < 4 || !is_closed( s, list ) ) continue;
            for ( const index_t t : list )
            {
                closed[ t ] = 1;
                open[ t ] = 0;
            }
        }
        working_surface out = s;
        out.segments.clear();
        out.remove_triangles( open );
        s.remove_triangles( closed );
        return out;
    }

    void turn_outward( working_surface& s, const std::vector<char>& marked )
    {
        std::unordered_map<index_t, double> volume;
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
        {
            if ( !marked[ t ] ) continue;
            // From a point near the surface, for accuracy.
            const auto& [ a, b, c ] = s.triangles[ t ];
            const auto& o = s.points[ s.triangles[ 0 ][ 0 ] ];
            volume[ s.bodies[ t ] ] += geometry::dot(
                geometry::sub( s.points[ a ], o ),
                geometry::cross( geometry::sub( s.points[ b ], o ), geometry::sub( s.points[ c ], o ) ) );
        }
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
        {
            if ( marked[ t ] && volume[ s.bodies[ t ] ] < 0 ) std::swap( s.triangles[ t ][ 1 ], s.triangles[ t ][ 2 ] );
        }
    }
} // namespace tetramesh::repair
