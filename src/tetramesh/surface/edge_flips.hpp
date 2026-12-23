#pragma once
// Constrained Delaunay triangulation by exchanging edges, for any triangulation T of a part
// of a plane with these members:
//
//   std::vector<edge> crossing_edges( edge uw )   those that cross uw
//   bool cross( edge x, edge y )                  whether they have an inner point of both in
//                                                 common
//   bool is_fixed( edge e )
//   void fix( edge e )
//   std::optional<edge> opposite( edge e )        the corners of its two triangles that are not
//                                                 on it; nothing if it has only one triangle
//   bool exchange( edge e )                       with the edge between these corners; false if
//                                                 the triangles form no convex quadrilateral
//   index_t split_at( edge e, edge uw )           adds a vertex where they cross and returns it,
//                                                 or an end of e next to it; invalid_index if
//                                                 this is not possible
//   bool is_better( edge other, edge e )          whether to exchange e with `other`

#include <tetramesh/index.hpp>

#include <cstddef>
#include <deque>
#include <optional>
#include <utility>
#include <vector>

namespace tetramesh::surface
{
    struct edge
    {
        index_t p;
        index_t q;
    };

    /// Makes uw an edge and fixes it. Fixed edges that cross it are split, so it can become a
    /// chain. No vertex may be on uw. False if rounding prevented it.
    template <class T>
    [[nodiscard]] bool connect( T& triangulation, const edge& uw )
    {
        const std::vector<edge> crossing = triangulation.crossing_edges( uw );
        for ( const edge& e : crossing )
        {
            if ( !triangulation.is_fixed( e ) ) continue;
            const index_t v = triangulation.split_at( e, uw );
            if ( v == invalid_index ) return false;
            return ( v == uw.p || connect( triangulation, { uw.p, v } ) ) &&
                   ( v == uw.q || connect( triangulation, { v, uw.q } ) );
        }
        // Exchanging the crossing edges, in turn, ends with uw itself. Only rounding can make
        // it go on.
        std::size_t steps_left = 100 * ( crossing.size() + 1 ) * ( crossing.size() + 1 );
        std::deque<edge> pending( crossing.begin(), crossing.end() );
        while ( !pending.empty() )
        {
            const edge e = pending.front();
            pending.pop_front();
            const std::optional<edge> other = triangulation.opposite( e );
            if ( !other || steps_left-- == 0 ) return false;
            if ( !triangulation.exchange( e ) )
                pending.push_back( e );
            else if ( triangulation.cross( uw, *other ) )
                pending.push_back( *other );
        }
        triangulation.fix( uw );
        return true;
    }

    /// Exchanges edges, starting with the given ones, until no other is better. Keeps the
    /// fixed ones.
    template <class T>
    void improve( T& triangulation, std::vector<edge> pending )
    {
        // Rounding could make it go on.
        std::size_t exchanges_left = 10 * ( pending.size() + 1 ) * ( pending.size() + 1 );
        while ( !pending.empty() && exchanges_left > 0 )
        {
            const edge e = pending.back();
            pending.pop_back();
            const std::optional<edge> other = triangulation.opposite( e );
            if ( !other || triangulation.is_fixed( e ) || !triangulation.is_better( *other, e ) ||
                 !triangulation.exchange( e ) )
                continue;
            --exchanges_left;
            for ( const index_t v : { e.p, e.q } )
            {
                pending.push_back( { v, other->p } );
                pending.push_back( { v, other->q } );
            }
        }
    }
} // namespace tetramesh::surface
