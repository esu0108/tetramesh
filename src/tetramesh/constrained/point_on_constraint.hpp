#pragma once
// Puts a point on a missing segment or facet where that removes one of the faces that it
// crosses: at the roundest position, and of those with as many digits at the most central
// one. Points on nearby, parallel segments then get the same positions. Otherwise, each
// could need another one on the next segment.

#include "tetramesh/constrained/constrained_triangulation.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    /// Where a constraint crosses a face.
    template <std::size_t N>
    struct crossing
    {
        std::array<double, N> at; ///< the parameters on the segment, or in the triangle
        tetrahedron_face face;
        index_t triangle = 0; ///< of a facet of several triangles
    };

    /// The crossings rounded to multiples of the step, the most central first.
    /// depth( parameters ): how far inside they are; not positive outside.
    template <std::size_t N, typename Depth>
    std::vector<crossing<N>> rounded( std::span<const crossing<N>> crossings, double step, const Depth& depth )
    {
        std::vector<std::pair<double, crossing<N>>> list; // with the negative depth
        for ( crossing<N> c : crossings )
        {
            for ( double& x : c.at ) x = std::nearbyint( x / step ) * step;
            if ( const double d = depth( c.at ); d > 0 ) list.push_back( { -d, c } );
        }
        std::stable_sort( list.begin(), list.end(),
                          []( const auto& a, const auto& b )
                          {
                              return std::tuple( a.first, a.second.triangle, a.second.at ) <
                                     std::tuple( b.first, b.second.triangle, b.second.at );
                          } );
        std::vector<crossing<N>> result;
        for ( const auto& [ d, c ] : list )
            if ( result.empty() || result.back().triangle != c.triangle || result.back().at != c.at )
                result.push_back( c );
        return result;
    }

    /// add( crossing ): adds the point to the store; invalid_index if that is not possible.
    /// Returns the point, or invalid_index if nothing changed.
    template <std::size_t N, typename Depth, typename Add>
    index_t put_point_on( constrained_triangulation& tr, std::span<const crossing<N>> crossings, double finest_step,
                          const Depth& depth, const Add& add )
    {
        const auto put = [ & ]( const crossing<N>& c, auto&& insert )
        {
            const index_t p = add( c );
            if ( p == invalid_index || insert( p, c.face ) ) return p;
            tr.remove_last_point();
            return invalid_index;
        };
        std::vector<tetrahedron_face> faces;
        for ( const crossing<N>& c : crossings ) faces.push_back( c.face );
        const auto insert = [ & ]( index_t p, const tetrahedron_face& near )
        {
            return tr.insert( p, near.t, faces );
        };
        for ( double step = 0.5; step >= finest_step; step *= 0.5 )
            for ( const crossing<N>& c : rounded( crossings, step, depth ) )
            {
                const bool was_tried = std::all_of( c.at.begin(), c.at.end(),
                                                    [ step ]( double x )
                                                    {
                                                        return std::fmod( x, 2 * step ) == 0;
                                                    } );
                if ( was_tried ) continue;
                if ( const index_t p = put( c, insert ); p != invalid_index ) return p;
            }
        // Next to an edge of the face, a rounded point can be on the wrong side of another one.
        const auto insert_on_face = [ & ]( index_t p, const tetrahedron_face& f )
        {
            return tr.insert_on_face( p, f );
        };
        for ( const crossing<N>& c : rounded( crossings, finest_step, depth ) )
            if ( const index_t p = put( c, insert_on_face ); p != invalid_index ) return p;
        return invalid_index;
    }
} // namespace tetramesh::constrained
