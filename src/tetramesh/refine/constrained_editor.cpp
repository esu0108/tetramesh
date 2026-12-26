#include "tetramesh/refine/constrained_editor.hpp"
#include "tetramesh/delaunay/point_editor.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/flat_hash_map.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    using delaunay::infinite_vertex;
    using geometry::sign;
    using support::sorted;

    namespace
    {
        template <typename T>
        void sort_unique( std::vector<T>& v )
        {
            std::sort( v.begin(), v.end() );
            v.erase( std::unique( v.begin(), v.end() ), v.end() );
        }
    } // namespace

    insert_outcome constrained_editor::refuse( insert_outcome why )
    {
        delaunay::point_editor( m_mesh.tr, context() ).remove_last();
        return why;
    }

    insert_outcome constrained_editor::insert( const insert_request& r, created_callback on_created )
    {
        // The start is changed too.
        if ( !owns( r.start ) ) return refuse( insert_outcome::foreign );
        const result<cavity> c = find_cavity( r );
        if ( !c )
        {
            ++m_rejected;
            return refuse( insert_outcome::rejected );
        }
        if ( c->foreign ) return refuse( insert_outcome::foreign );
        if ( c->blocked )
        {
            m_blocking = c->blocking_face;
            return refuse( insert_outcome::blocked );
        }
        find_encroached( r, *c );
        if ( !m_hit_edges.empty() || !m_hit_faces.empty() ) return refuse( insert_outcome::encroaches );
        if ( !keeps_distance( r, *c ) )
        {
            ++m_below_floor;
            return refuse( insert_outcome::rejected );
        }
        const std::vector<index_t> created = commit( r, *c );
        if ( created.empty() )
        {
            ++m_rejected;
            return refuse( insert_outcome::rejected );
        }
        for ( index_t t : created ) on_created( t );
        push_star( r.point, *c, created );
        flip_faces( on_created );
        return insert_outcome::inserted;
    }

    void constrained_editor::push_star( index_t p, const cavity& c, std::span<const index_t> created )
    {
        // A face between two new tetrahedra is checked from the later one.
        support::flat_hash_set<index_t, support::mix_hash> earlier;
        earlier.reserve( created.size() );
        for ( std::size_t k = 0; k < created.size(); ++k )
        {
            earlier.insert( created[ k ] );
            if ( m_mesh.tr.is_ghost( created[ k ] ) ) continue;
            const auto& tet = m_mesh.tr.tet( created[ k ] );
            std::uint32_t faces = 0;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const bool check = tet.v[ i ] == p
                                       ? !c.boundary[ k ].settled
                                       : earlier.contains( tet.neighbor( i ) );
                if ( check ) faces |= 1u << i;
            }
            if ( faces != 0 ) m_flip_stack.push_back( { created[ k ], tet.v, faces } );
        }
    }

    result<constrained_editor::cavity> constrained_editor::find_cavity( const insert_request& r ) const
    {
        const auto is_constraint = [ this ]( const triple& f )
        {
            return m_constraints.is_constraint( f );
        };
        const auto is_crossable = [ this, &r ]( const triple& f )
        {
            const index_t* facet = m_constraints.find_face( sorted( f ) );
            const auto& crossable = r.crossable_facets;
            return facet != nullptr && std::find( crossable.begin(), crossable.end(), *facet ) != crossable.end();
        };
        delaunay::triangulation::face_predicate can_cross;
        if ( !r.crossable_facets.empty() ) can_cross = is_crossable;
        const auto is_constraint_edge = [ this, &r ]( index_t a, index_t b )
        {
            const std::uint64_t k = edge_key( a, b );
            return k != r.splitting_edge && m_constraints.has_edge( k );
        };
        if ( m_round == nullptr )
            return m_mesh.tr.find_cavity( r.point, r.start, is_constraint, can_cross, is_constraint_edge );
        const auto is_own = [ this ]( index_t t )
        {
            return owns( t );
        };
        const delaunay::triangulation::search_region region{ is_own, m_round->region.bounds };
        return m_mesh.tr.find_cavity( r.point, r.start, is_constraint, can_cross, is_constraint_edge, &region );
    }

    void constrained_editor::find_encroached( const insert_request& r, const cavity& c )
    {
        m_hit_edges.clear();
        m_hit_faces.clear();
        for ( const auto& [ a, b ] : c.edges_between )
            if ( const std::uint64_t k = edge_key( a, b ); m_splittable( k ) ) m_hit_edges.push_back( k );
        if ( r.check_encroachment ) find_encroached_in_cavity( r, c );
        sort_unique( m_hit_edges );
        sort_unique( m_hit_faces );
    }

    void constrained_editor::find_encroached_in_cavity( const insert_request& r, const cavity& c )
    {
        const vec p = m_mesh.position( r.point );
        for ( index_t t : c.tets )
        {
            const tetrahedron_vertices& v = m_mesh.tr.tet( t ).v;
            if ( !m_constraints.may_have_edge( v ) ) continue;
            for_each_edge( v,
                           [ & ]( index_t a, index_t b )
                           {
                               if ( a == infinite_vertex || b == infinite_vertex ) return;
                               const std::uint64_t k = edge_key( a, b );
                               if ( m_constraints.has_edge( k ) &&
                                    encroaches_segment( p, m_mesh.position( a ), m_mesh.position( b ) ) )
                                   m_hit_edges.push_back( k );
                           } );
            if ( !r.check_faces || !m_constraints.may_have_face( v ) ) continue;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const triple f = sorted( support::inward_face( v, i ) );
                if ( m_constraints.has_face( f ) &&
                     encroaches_triangle( p, m_mesh.position( f[ 0 ] ), m_mesh.position( f[ 1 ] ),
                                          m_mesh.position( f[ 2 ] ) ) )
                    m_hit_faces.push_back( f );
            }
        }
    }

    bool constrained_editor::keeps_distance( const insert_request& r, const cavity& c )
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        const vec p = m_mesh.position( r.point );
        double nearest2 = infinity;
        double size = infinity; // an upper bound of the feature size at p
        // Points on the other side of a surface of the output do not matter.
        for ( const auto& b : c.boundary )
        {
            if ( !m_mesh.usable( b.owner ) ) continue;
            for ( const index_t x : b.face )
            {
                const vec d = sub( m_mesh.position( x ), p );
                const double d2 = dot( d, d );
                nearest2 = std::min( nearest2, d2 );
                if ( m_feature_size != nullptr ) size = std::min( size, ( *m_feature_size )[ x ] + std::sqrt( d2 ) );
            }
        }
        // On a constraint outside the output, where no tetrahedron would use the point.
        if ( nearest2 == infinity ) return false;
        const double nearest = std::sqrt( nearest2 );
        const edge_floor floor = r.floor();
        if ( m_feature_size == nullptr ) return !( nearest < floor.at( infinity ) );
        // If p keeps the distance for the upper bound, it also does for the exact size. Only
        // points on constraints need the exact size later.
        const bool is_interior = m_mesh.tr.store().is_interior( r.point );
        if ( !is_interior || nearest < floor.at( size ) )
        {
            size = std::min( size, m_feature_field->at( p, size, directions_into( p, c ) ) );
            if ( nearest < floor.at( size ) ) return false;
        }
        if ( m_feature_size->size() <= r.point )
            m_feature_size->resize( std::size_t{ r.point } + 1, size ); // never in a round
        ( *m_feature_size )[ r.point ] = size;
        return true;
    }

    meshed_directions constrained_editor::directions_into( const vec& p, const cavity& c ) const
    {
        meshed_directions directions( p );
        for ( const auto& b : c.boundary )
            if ( m_mesh.usable( b.owner ) )
                directions.add( m_mesh.position( b.face[ 0 ] ), m_mesh.position( b.face[ 1 ] ),
                                m_mesh.position( b.face[ 2 ] ) );
        return directions;
    }

    std::vector<constrained_editor::subfacet> constrained_editor::subfacets_inside( const cavity& c ) const
    {
        std::vector<subfacet> inside;
        for ( index_t t : c.tets )
        {
            const auto& tet = m_mesh.tr.tet( t );
            if ( !m_constraints.may_have_face( tet.v ) ) continue;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const triple f = sorted( support::inward_face( tet.v, i ) );
                const index_t* facet = m_constraints.find_face( f );
                // The tetrahedra of the cavity are sorted.
                if ( facet != nullptr && std::binary_search( c.tets.begin(), c.tets.end(), tet.neighbor( i ) ) )
                    inside.push_back( { f, *facet } );
            }
        }
        sort_unique( inside );
        return inside;
    }

    std::vector<index_t> constrained_editor::commit( const insert_request& r, const cavity& c )
    {
        const index_t p = r.point;
        const std::vector<subfacet> split = subfacets_inside( c );
        std::vector<tetrahedron_space> spaces;
        spaces.reserve( c.boundary.size() );
        for ( const auto& b : c.boundary ) spaces.push_back( m_mesh.space( b.owner ) );
        const auto created = m_mesh.tr.commit_cavity( p, c, context() );
        if ( !created ) return {};
        m_mesh.ensure_slots();
        for ( std::size_t k = 0; k < created->size(); ++k ) m_mesh.set_space( ( *created )[ k ], spaces[ k ] );
        for ( const auto& [ f, facet ] : split )
        {
            m_constraints.erase_face( f );
            for ( std::size_t e = 0; e < 3; ++e )
            {
                const triple part = sorted( { p, f[ e ], f[ ( e + 1 ) % 3 ] } );
                if ( m_mesh.tr.has_face( part[ 0 ], part[ 1 ], part[ 2 ] ) ) m_constraints.set_face( part, facet );
            }
        }
        // Before the flips, which must keep the halves.
        if ( r.splitting_edge != no_edge )
        {
            const input_segment segment = *m_constraints.find_edge( r.splitting_edge );
            const auto [ u, v ] = edge_vertices( r.splitting_edge );
            m_constraints.erase_edge( r.splitting_edge );
            m_constraints.set_edge( edge_key( u, p ), segment );
            m_constraints.set_edge( edge_key( p, v ), segment );
        }
        return *created;
    }

    void constrained_editor::push_faces( index_t t )
    {
        if ( is_live( t ) ) m_flip_stack.push_back( { t, m_mesh.tr.tet( t ).v, all_faces } );
    }

    bool constrained_editor::violates_delaunay( index_t t, std::size_t i ) const
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        const tetrahedron_vertices& v = tr.tet( t ).v;
        const index_t neighbor = tr.tet( t ).neighbor( i );
        if ( tr.is_ghost( neighbor ) ) return false;
        const auto [ a, b, c ] = support::inward_face( v, i );
        if ( m_constraints.is_constraint( { a, b, c } ) ) return false;
        const index_t e = other_vertex( tr.tet( neighbor ).v, a, b, c );
        return geometry::insphere( tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ], e ) == sign::positive;
    }

    void constrained_editor::restore_delaunay( std::span<const index_t> seeds, created_callback on_created,
                                               unsigned threads )
    {
        // Most faces need no flip. The others are checked again, as flips change them.
        std::vector<std::uint8_t> faces( seeds.size(), 0 );
        support::parallel_for( seeds.size(), 1024, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( std::size_t k = begin; k < end; ++k )
                                       for ( std::size_t i = 0; i < 4 && is_live( seeds[ k ] ); ++i )
                                           if ( violates_delaunay( seeds[ k ], i ) )
                                               faces[ k ] = static_cast<std::uint8_t>( faces[ k ] | 1u << i );
                               } );
        for ( std::size_t k = 0; k < seeds.size(); ++k )
            if ( faces[ k ] != 0 ) m_flip_stack.push_back( { seeds[ k ], m_mesh.tr.tet( seeds[ k ] ).v, faces[ k ] } );
        flip_faces( on_created );
    }

    void constrained_editor::flip_faces( created_callback on_created )
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        std::vector<index_t> created;
        const std::size_t limit = 64 * tr.slot_count() + 1024;
        for ( std::size_t checks = 0; !m_flip_stack.empty() && checks < limit; ++checks )
        {
            face_entry& top = m_flip_stack.back();
            const index_t t = top.t;
            const tetrahedron_vertices v = top.v;
            const auto i = static_cast<std::size_t>( std::bit_width( top.faces ) - 1 );
            top.faces ^= 1u << i;
            if ( top.faces == 0 ) m_flip_stack.pop_back();
            if ( t >= tr.slot_count() || !tr.alive( t ) || tr.tet( t ).v != v ) continue;
            if ( !flip( t, i, created ) ) continue;
            ++m_flips;
            for ( index_t n : created )
            {
                on_created( n );
                push_faces( n );
            }
        }
        m_flip_stack.clear();
        // The first call takes every tetrahedron: do not keep that much.
        if ( m_flip_stack.capacity() > ( std::size_t{ 1 } << 16 ) ) std::vector<face_entry>().swap( m_flip_stack );
    }

    bool constrained_editor::flip( index_t t, std::size_t i, std::vector<index_t>& created )
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        if ( !violates_delaunay( t, i ) ) return false;
        const tetrahedron_vertices v = tr.tet( t ).v;
        const index_t neighbor = tr.tet( t ).neighbor( i );
        const triple face = support::inward_face( v, i );
        const auto [ a, b, c ] = face;
        const flip_face f{ t, neighbor, face, v[ i ], other_vertex( tr.tet( neighbor ).v, a, b, c ) };
        flip_result done = flip_2_3( f, created );
        const std::array<triple, 3> rotations{ { { a, b, c }, { b, c, a }, { c, a, b } } };
        for ( const auto& [ x, y, z ] : rotations )
            if ( done == flip_result::impossible ) done = flip_4_4( f, x, y, z, created );
        for ( const auto& [ x, y, z ] : rotations )
            if ( done == flip_result::impossible ) done = flip_3_2( f, x, y, z, created );
        if ( done == flip_result::deferred ) m_round->deferred_flips.push_back( t );
        return done == flip_result::flipped;
    }

    constrained_editor::flip_result constrained_editor::flip_2_3( const flip_face& f, std::vector<index_t>& created )
    {
        const auto [ a, b, c ] = f.face;
        const std::array<tetrahedron_vertices, 3> tets{ m_mesh.oriented( { a, b, f.d, f.e } ),
                                                        m_mesh.oriented( { b, c, f.d, f.e } ),
                                                        m_mesh.oriented( { c, a, f.d, f.e } ) };
        const std::array<index_t, 2> old{ f.t, f.neighbor };
        return replace( old, tets, created );
    }

    bool constrained_editor::collect_ring( index_t t, index_t x, index_t y, std::size_t size )
    {
        m_around.clear();
        const bool closed = m_mesh.walk_around_edge( t, x, y,
                                                     [ & ]( index_t next, index_t )
                                                     {
                                                         m_around.push_back( next );
                                                         return m_around.size() <= size;
                                                     } );
        return closed && m_around.size() == size;
    }

    constrained_editor::flip_result constrained_editor::flip_4_4( const flip_face& f, index_t x, index_t y, index_t z,
                                                                  std::vector<index_t>& created )
    {
        const delaunay::triangulation& tr = m_mesh.tr;
        const index_t d = f.d, e = f.e;
        if ( geometry::orient3d( tr.store(), x, y, d, e ) != sign::zero || m_constraints.has_edge( edge_key( x, y ) ) )
            return flip_result::impossible;
        // Both may be subfacets of one facet: then this is an edge flip in it.
        const index_t* facet_d = m_constraints.find_face( sorted( { x, y, d } ) );
        const index_t* facet_e = m_constraints.find_face( sorted( { x, y, e } ) );
        const bool in_facet = facet_d != nullptr && facet_e != nullptr && *facet_d == *facet_e;
        if ( !in_facet && ( facet_d != nullptr || facet_e != nullptr ) ) return flip_result::impossible;
        const index_t facet = in_facet ? *facet_d : invalid_index;
        if ( !collect_ring( f.t, x, y, 4 ) ) return flip_result::impossible;
        std::erase_if( m_around,
                       [ & ]( index_t t )
                       {
                           return t == f.t || t == f.neighbor;
                       } );
        if ( m_around.size() != 2 ) return flip_result::impossible;
        const index_t other = m_around[ 0 ], another = m_around[ 1 ];
        const int ghosts = ( tr.is_ghost( other ) ? 1 : 0 ) + ( tr.is_ghost( another ) ? 1 : 0 );
        std::vector<tetrahedron_vertices> tets{ m_mesh.oriented( { z, d, e, x } ), m_mesh.oriented( { z, d, e, y } ) };
        std::vector<index_t> parents{ f.t, f.t };
        if ( ghosts == 0 )
        {
            // The fourth vertex around xy.
            const auto [ p, q ] = opposite_edge( tr.tet( other ).v, x, y );
            const index_t w = p == d || p == e ? q : p;
            if ( w == d || w == e || m_constraints.is_constraint( { x, y, w } ) ) return flip_result::impossible;
            tets.push_back( m_mesh.oriented( { w, d, e, x } ) );
            tets.push_back( m_mesh.oriented( { w, d, e, y } ) );
            parents.insert( parents.end(), { other, other } );
        }
        else if ( ghosts == 2 && in_facet )
        {
            // A hull facet: its two ghosts are replaced as well.
            const tetrahedron_vertices ghost = tr.tet( has_vertex( tr.tet( other ).v, d ) ? other : another ).v;
            tets.push_back( replaced( ghost, x, e ) );
            tets.push_back( replaced( ghost, y, e ) );
        }
        else
        {
            return flip_result::impossible;
        }
        const std::array<index_t, 4> old{ f.t, f.neighbor, other, another };
        const flip_result done = replace( old, tets, created, parents );
        if ( done == flip_result::flipped && in_facet )
        {
            m_constraints.erase_face( sorted( { x, y, d } ) );
            m_constraints.erase_face( sorted( { x, y, e } ) );
            m_constraints.set_face( sorted( { d, e, x } ), facet );
            m_constraints.set_face( sorted( { d, e, y } ), facet );
        }
        return done;
    }

    constrained_editor::flip_result constrained_editor::flip_3_2( const flip_face& f, index_t x, index_t y, index_t z,
                                                                  std::vector<index_t>& created )
    {
        const index_t d = f.d, e = f.e;
        if ( m_constraints.has_edge( edge_key( x, y ) ) || m_constraints.is_constraint( { x, y, d } ) ||
             m_constraints.is_constraint( { x, y, e } ) )
            return flip_result::impossible;
        if ( !collect_ring( f.t, x, y, 3 ) ) return flip_result::impossible;
        const auto third = std::find_if( m_around.begin(), m_around.end(),
                                         [ & ]( index_t t )
                                         {
                                             return t != f.t && t != f.neighbor;
                                         } );
        const tetrahedron_vertices& v = m_mesh.tr.tet( *third ).v;
        if ( !has_vertex( v, d ) || !has_vertex( v, e ) ) return flip_result::impossible;
        const std::array<tetrahedron_vertices, 2> tets{ m_mesh.oriented( { z, d, e, x } ),
                                                        m_mesh.oriented( { z, d, e, y } ) };
        const std::array<index_t, 3> old{ f.t, f.neighbor, *third };
        return replace( old, tets, created );
    }

    constrained_editor::flip_result constrained_editor::replace( std::span<const index_t> old,
                                                                 std::span<const tetrahedron_vertices> tets,
                                                                 std::vector<index_t>& created,
                                                                 std::span<const index_t> parents )
    {
        const bool owned = std::all_of( old.begin(), old.end(),
                                        [ & ]( index_t t )
                                        {
                                            return owns( t );
                                        } );
        if ( !owned ) return flip_result::deferred;
        for ( const tetrahedron_vertices& v : tets )
            if ( is_finite( v ) && !m_mesh.is_positive( v ) ) return flip_result::impossible;
        index_t parent = old.front();
        for ( index_t t : old )
            if ( !m_mesh.tr.is_ghost( t ) ) parent = t;
        std::vector<tetrahedron_space> spaces( tets.size(), m_mesh.space( parent ) );
        for ( std::size_t k = 0; k < parents.size(); ++k ) spaces[ k ] = m_mesh.space( parents[ k ] );
        std::vector<index_t> new_tets;
        if ( !m_mesh.tr.replace_tetrahedra( old, tets, &new_tets, context() ) ) return flip_result::impossible;
        m_mesh.ensure_slots();
        for ( std::size_t k = 0; k < new_tets.size(); ++k ) m_mesh.set_space( new_tets[ k ], spaces[ k ] );
        created = std::move( new_tets );
        return flip_result::flipped;
    }
} // namespace tetramesh::refine
