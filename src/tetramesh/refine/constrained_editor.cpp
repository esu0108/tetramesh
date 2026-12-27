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
        for ( const auto& b : c.boundary )
        {
            if ( !m_mesh.is_tetrahedron( b.owner ) ) continue;
            for ( const index_t x : b.face )
            {
                const vec d = sub( m_mesh.position( x ), p );
                const double d2 = dot( d, d );
                nearest2 = std::min( nearest2, d2 );
                if ( m_feature_size != nullptr ) size = std::min( size, ( *m_feature_size )[ x ] + std::sqrt( d2 ) );
            }
        }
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
            if ( m_mesh.is_tetrahedron( b.owner ) )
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
        std::vector<std::int32_t> regions;
        regions.reserve( c.boundary.size() );
        for ( const auto& b : c.boundary ) regions.push_back( m_mesh.region[ b.owner ] );
        const auto created = m_mesh.tr.commit_cavity( p, c, context() );
        if ( !created ) return {};
        m_mesh.ensure_slots();
        for ( std::size_t k = 0; k < created->size(); ++k ) m_mesh.region[ ( *created )[ k ] ] = regions[ k ];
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

    std::optional<delaunay::inner_face> constrained_editor::face_to_flip( index_t t, std::size_t i ) const
    {
        const auto f = delaunay::inner_face_at( m_mesh.tr, t, i );
        if ( !f || m_constraints.is_constraint( f->vertices ) || !delaunay::violates_delaunay( m_mesh.tr, *f ) )
            return std::nullopt;
        return f;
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
                                           if ( face_to_flip( seeds[ k ], i ) )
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
        const std::size_t limit = delaunay::max_flip_checks( tr );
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
        const auto f = face_to_flip( t, i );
        if ( !f ) return false;
        const auto defer = [ & ]
        {
            m_round->deferred_flips.push_back( t );
            return false;
        };
        if ( !owns( t ) || !owns( f->neighbor ) ) return defer();
        const auto are_in_one_facet = [ this ]( const triple& g, const triple& h )
        {
            const index_t* one = m_constraints.find_face( sorted( g ) );
            const index_t* other = m_constraints.find_face( sorted( h ) );
            return one != nullptr && other != nullptr && *one == *other;
        };
        const auto flip = delaunay::find_flip( m_mesh.tr, *f,
                                               { [ this ]( index_t a, index_t b )
                                                 {
                                                     return m_constraints.has_edge( edge_key( a, b ) );
                                                 },
                                                 [ this ]( const triple& g )
                                                 {
                                                     return m_constraints.is_constraint( g );
                                                 },
                                                 are_in_one_facet } );
        if ( !flip ) return false;
        for ( const index_t old : flip->old() )
            if ( !owns( old ) ) return defer();
        if ( !replace( *flip, created ) ) return false;
        if ( flip->removed_edge() ) flip_in_facet( *flip->removed_edge(), { f->d, f->e } );
        return true;
    }

    bool constrained_editor::replace( const delaunay::lawson_flip& flip, std::vector<index_t>& created )
    {
        std::vector<std::int32_t> regions;
        for ( const index_t parent : flip.parents() ) regions.push_back( m_mesh.region[ parent ] );
        std::vector<index_t> new_tets;
        if ( !m_mesh.tr.replace_tetrahedra( flip.old(), flip.now(), &new_tets, context() ) ) return false;
        m_mesh.ensure_slots();
        for ( std::size_t k = 0; k < new_tets.size(); ++k ) m_mesh.region[ new_tets[ k ] ] = regions[ k ];
        created = std::move( new_tets );
        return true;
    }

    void constrained_editor::flip_in_facet( const std::array<index_t, 2>& before, const std::array<index_t, 2>& now )
    {
        const auto [ x, y ] = before;
        const auto [ d, e ] = now;
        const index_t* found = m_constraints.find_face( sorted( { x, y, d } ) );
        if ( found == nullptr ) return;
        const index_t facet = *found;
        m_constraints.erase_face( sorted( { x, y, d } ) );
        m_constraints.erase_face( sorted( { x, y, e } ) );
        m_constraints.set_face( sorted( { d, e, x } ), facet );
        m_constraints.set_face( sorted( { d, e, y } ), facet );
    }
} // namespace tetramesh::refine
