#include "tetramesh/delaunay/lawson_flip.hpp"

#include <algorithm>
#include <vector>

namespace tetramesh::delaunay
{
    using geometry::sign;
    using support::other_vertex;

    std::optional<inner_face> inner_face_at( const triangulation& tr, index_t t, std::size_t i )
    {
        const auto& v = tr.tet( t ).v;
        const index_t neighbor = tr.tet( t ).neighbor( i );
        if ( tr.is_ghost( neighbor ) ) return std::nullopt;
        const triple f = support::inward_face( v, i );
        return inner_face{ t, neighbor, f, v[ i ], other_vertex( tr.tet( neighbor ).v, f[ 0 ], f[ 1 ], f[ 2 ] ) };
    }

    bool violates_delaunay( const triangulation& tr, const inner_face& f )
    {
        const auto& v = tr.tet( f.t ).v;
        return geometry::insphere( tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ], f.e ) == sign::positive;
    }

    sign side_of_edge( const triangulation& tr, const inner_face& f, std::size_t k )
    {
        return geometry::orient3d( tr.store(), f.vertices[ ( k + 1 ) % 3 ], f.vertices[ k ], f.d, f.e );
    }

    std::optional<lawson_flip> find_flip( const triangulation& tr, const inner_face& f,
                                          const flip_constraints& constraints )
    {
        const auto [ a, b, c ] = f.vertices;
        const index_t d = f.d, e = f.e;
        std::array<sign, 3> sides{};
        for ( std::size_t k = 0; k < 3; ++k ) sides[ k ] = side_of_edge( tr, f, k );
        const auto inside = std::count( sides.begin(), sides.end(), sign::positive );
        lawson_flip flip;
        flip.remove( f.t );
        flip.remove( f.neighbor );
        if ( inside == 3 )
        {
            flip.add( { b, a, d, e }, f.t );
            flip.add( { c, b, d, e }, f.t );
            flip.add( { a, c, d, e }, f.t );
            return flip;
        }
        if ( inside < 2 ) return std::nullopt;

        // de replaces the edge xy.
        const auto k = static_cast<std::size_t>( std::find_if( sides.begin(), sides.end(),
                                                               []( sign s )
                                                               {
                                                                   return s != sign::positive;
                                                               } ) -
                                                 sides.begin() );
        const index_t x = f.vertices[ k ], y = f.vertices[ ( k + 1 ) % 3 ], z = f.vertices[ ( k + 2 ) % 3 ];
        const triple beside_d{ x, y, d }, beside_e{ x, y, e };
        if ( constraints.has_edge( x, y ) ) return std::nullopt;
        const bool are_crossed = sides[ k ] == sign::zero;
        if ( ( constraints.has_face( beside_d ) || constraints.has_face( beside_e ) ) &&
             !( are_crossed && constraints.are_in_one_facet( beside_d, beside_e ) ) )
            return std::nullopt;
        std::vector<index_t> others; // around xy
        const bool complete = tr.walk_around_edge( f.t, x, y,
                                                   [ & ]( index_t t, index_t )
                                                   {
                                                       if ( t != f.t && t != f.neighbor ) others.push_back( t );
                                                       return others.size() <= 2;
                                                   } );
        if ( !complete || others.size() != ( are_crossed ? 2u : 1u ) ) return std::nullopt;
        flip.m_removed_edge = { x, y };
        flip.add( { d, z, e, x }, f.t );
        flip.add( { z, d, e, y }, f.t );
        for ( const index_t t : others ) flip.remove( t );
        const auto ghosts = std::count_if( others.begin(), others.end(),
                                           [ & ]( index_t t )
                                           {
                                               return tr.is_ghost( t );
                                           } );
        if ( !are_crossed ) return ghosts == 0 ? std::optional( flip ) : std::nullopt;
        if ( ghosts == 1 ) return std::nullopt;
        if ( ghosts == 2 )
        {
            // The ghost at d, with e instead of one end of the edge.
            const auto& first = tr.tet( others[ 0 ] ).v;
            const auto& ghost = support::place_of( first, d ) < 4 ? first : tr.tet( others[ 1 ] ).v;
            for ( const index_t end : { x, y } )
            {
                auto v = ghost;
                std::replace( v.begin(), v.end(), end, e );
                flip.add( v, f.t );
            }
            return flip;
        }
        // The fourth vertex around the edge.
        const auto& beyond = tr.tet( others[ 0 ] ).v;
        const index_t p = other_vertex( beyond, x, y, d ), w = p == e ? other_vertex( beyond, x, y, e ) : p;
        if ( w == d || constraints.has_face( { x, y, w } ) ) return std::nullopt;
        flip.add( { w, d, e, x }, others[ 0 ] );
        flip.add( { d, w, e, y }, others[ 0 ] );
        for ( const auto& v : flip.now().subspan( 2 ) )
            if ( geometry::orient3d( tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != sign::positive )
                return std::nullopt;
        return flip;
    }
} // namespace tetramesh::delaunay
