#include "tetramesh/repair/contacts.hpp"

#include "tetramesh/arrangement/connect.hpp"
#include "tetramesh/arrangement/intersections.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace tetramesh::repair
{
    namespace
    {
        // Per triangle: whether its piece, connected by vertices, has one of the triangles or an
        // edge of more than two.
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
            for ( std::size_t t = 0; t < out.size(); ++t )
                out[ t ] = has_contact[ pieces.find( s.triangles[ t ][ 0 ] ) ];
            return out;
        }
    } // namespace

    contacts find_contacts( const working_surface& s, double size, unsigned threads )
    {
        contacts out{ s, {}, {} };
        align_coordinates( out.surface, coordinate_rounding * size );
        merge_equal_vertices( out.surface );
        out.intersections = find_intersections( out.surface, threads );
        std::vector<index_t> meeting;
        for ( const auto& p : out.intersections ) meeting.insert( meeting.end(), p.begin(), p.end() );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            if ( out.surface.triangles[ t ] != s.triangles[ t ] ) meeting.push_back( static_cast<index_t>( t ) );
        out.marked = pieces_with_contact( out.surface, meeting );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
            for ( const index_t v : out.surface.triangles[ t ] )
                if ( !out.marked[ t ] ) out.surface.points[ v ] = s.points[ v ];
        if ( std::find( out.marked.begin(), out.marked.end(), 1 ) == out.marked.end() ) out.marked.clear();
        return out;
    }
} // namespace tetramesh::repair
