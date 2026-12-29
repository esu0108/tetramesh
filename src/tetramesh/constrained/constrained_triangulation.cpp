#include "tetramesh/constrained/constrained_triangulation.hpp"

#include "tetramesh/constrained/edge_ring.hpp"
#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/lawson_flip.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    using delaunay::infinite_vertex;
    using geometry::sign;
    using support::edge_key;

    namespace
    {
        using tetrahedron_vertices = std::array<index_t, 4>;

        bool contains( const triple& f, index_t x )
        {
            return support::place_of( f, x ) < f.size();
        }
    } // namespace

    bool constrained_triangulation::is_positive( const tetrahedron_vertices& v ) const
    {
        return geometry::orient3d( m_tr.store(), v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::positive;
    }

    bool constrained_triangulation::is_crossed( missing_constraint& c, const tetrahedron_face& f ) const
    {
        return !m_tr.is_ghost( m_tr.tet( f.t ).neighbor( f.i ) ) &&
               c.crosses( support::inward_face( vertices_of( f.t ), f.i ) );
    }

    std::vector<tetrahedron_face> constrained_triangulation::crossed_faces( missing_constraint& c )
    {
        std::vector<tetrahedron_face> crossed;
        std::vector<index_t> found, star;
        support::flat_hash_set<index_t, support::mix_hash> seen;
        const auto visit = [ & ]( index_t t )
        {
            if ( seen.insert( t ) ) found.push_back( t );
        };
        for ( const index_t v : c.vertices() )
        {
            m_tr.star( v, star );
            for ( const index_t t : star ) visit( t );
        }
        for ( std::size_t k = 0; k < found.size(); ++k )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t t = found[ k ], neighbor = m_tr.tet( t ).neighbor( i );
                if ( !is_crossed( c, { t, i } ) ) continue;
                // Both tetrahedra at the face are visited.
                if ( t < neighbor ) crossed.push_back( { t, i } );
                visit( neighbor );
            }
        return crossed;
    }

    bool constrained_triangulation::remove_crossed_faces( missing_constraint& c )
    {
        m_replacements.clear();
        m_stuck.clear();
        const std::size_t changed_before = m_changed.size();
        while ( true )
        {
            const std::vector<tetrahedron_face> crossed = crossed_faces( c );
            if ( crossed.empty() ) return true;
            if ( remove_some( c, crossed ) ) continue;
            if ( undo() ) m_changed.resize( changed_before );
            return false;
        }
    }

    bool constrained_triangulation::remove_some( missing_constraint& c, std::span<const tetrahedron_face> faces )
    {
        bool any = false;
        for ( const tetrahedron_face& f : faces )
        {
            if ( !m_tr.alive( f.t ) || !is_crossed( c, f ) ) continue;
            const auto [ x, y, z ] = support::inward_face( vertices_of( f.t ), f.i );
            if ( remove_face( c, f ) || remove_edge( c, f.t, x, y ) || remove_edge( c, f.t, y, z ) ||
                 remove_edge( c, f.t, z, x ) )
                any = true;
        }
        return any;
    }

    bool constrained_triangulation::remove_face( missing_constraint& c, const tetrahedron_face& face )
    {
        const auto f = delaunay::inner_face_at( m_tr, face.t, face.i );
        if ( !f || m_kept.has_face( f->vertices ) ) return false;
        const auto [ x, y, z ] = f->vertices;
        const index_t d = f->d, e = f->e;
        if ( c.crosses( { x, d, e } ) || c.crosses( { y, d, e } ) || c.crosses( { z, d, e } ) ) return false;
        return replace( std::array{ f->t, f->neighbor },
                        std::array<tetrahedron_vertices, 3>{ { { y, x, d, e }, { z, y, d, e }, { x, z, d, e } } } );
    }

    bool constrained_triangulation::remove_edge( missing_constraint& c, index_t t, index_t x, index_t y )
    {
        if ( m_stuck.count( edge_key( x, y ) ) != 0 ) return false;
        if ( const auto ring = ring_around( m_tr, m_kept, t, x, y ) )
        {
            const auto crosses = [ & ]( const triple& f )
            {
                return c.crosses( f );
            };
            if ( const auto r = without_edge( m_tr, *ring, crosses ); r && replace( r->old, r->now ) ) return true;
        }
        m_stuck.emplace( edge_key( x, y ), 1 );
        return false;
    }

    bool constrained_triangulation::replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> now )
    {
        replacement r;
        r.removed.assign( old.begin(), old.end() );
        for ( const index_t t : old ) r.before.push_back( vertices_of( t ) );
        if ( !m_tr.replace_tetrahedra( old, now, &r.created ) ) return false;
        const auto touch_edges = [ & ]( const tetrahedron_vertices& v )
        {
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j ) m_stuck.erase( edge_key( v[ i ], v[ j ] ) );
        };
        std::for_each( r.before.begin(), r.before.end(), touch_edges );
        std::for_each( now.begin(), now.end(), touch_edges );
        remember( r.created );
        m_replacements.push_back( std::move( r ) );
        return true;
    }

    bool constrained_triangulation::undo()
    {
        // The tetrahedra put back have other ids than before.
        std::unordered_map<index_t, index_t> renamed;
        for ( auto r = m_replacements.rbegin(); r != m_replacements.rend(); ++r )
        {
            for ( index_t& t : r->created )
                if ( const auto it = renamed.find( t ); it != renamed.end() ) t = it->second;
            std::vector<index_t> restored;
            if ( !m_tr.replace_tetrahedra( r->created, r->before, &restored ) ) return false;
            for ( std::size_t i = 0; i < restored.size(); ++i ) renamed[ r->removed[ i ] ] = restored[ i ];
        }
        return true;
    }

    bool constrained_triangulation::insert( index_t p, index_t start, std::span<const tetrahedron_face> crossed )
    {
        const auto is_kept_face = [ this ]( const triple& f )
        {
            return m_kept.has_face( f );
        };
        const auto is_kept_edge = [ this ]( index_t a, index_t b )
        {
            return m_kept.has_edge( a, b );
        };
        const auto cavity = delaunay::find_cavity( m_tr, p, start, is_kept_face, {}, is_kept_edge );
        if ( !cavity || cavity->blocked ) return false;
        const auto is_removed = [ & ]( const tetrahedron_face& f )
        {
            const auto& tets = cavity->tets; // sorted
            return std::binary_search( tets.begin(), tets.end(), f.t ) &&
                   std::binary_search( tets.begin(), tets.end(), m_tr.tet( f.t ).neighbor( f.i ) );
        };
        if ( std::none_of( crossed.begin(), crossed.end(), is_removed ) ) return false;
        const auto created = m_tr.commit_cavity( p, *cavity );
        if ( !created ) return false;
        remember( *created );
        return true;
    }

    bool constrained_triangulation::insert_on_face( index_t p, const tetrahedron_face& f )
    {
        std::vector<index_t> region{ f.t, m_tr.tet( f.t ).neighbor( f.i ) };
        support::flat_hash_set<index_t, support::mix_hash> in_region;
        for ( const index_t t : region ) in_region.insert( t );
        std::vector<tetrahedron_face> seen; // from p
        for ( std::size_t k = 0; k < region.size(); ++k )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t neighbor = m_tr.tet( region[ k ] ).neighbor( i );
                if ( in_region.contains( neighbor ) ) continue;
                const triple face = support::inward_face( vertices_of( region[ k ] ), i );
                if ( contains( face, infinite_vertex ) || is_positive( { face[ 0 ], face[ 1 ], face[ 2 ], p } ) )
                    seen.push_back( { region[ k ], i } );
                else
                {
                    region.push_back( neighbor );
                    in_region.insert( neighbor );
                }
            }
        std::vector<tetrahedron_vertices> now;
        for ( const auto& [ t, i ] : seen )
        {
            if ( in_region.contains( m_tr.tet( t ).neighbor( i ) ) ) continue;
            now.push_back( vertices_of( t ) );
            now.back()[ i ] = p;
        }
        std::vector<index_t> created;
        if ( m_kept.would_lose_any( m_tr, region, now ) || !m_tr.insert_by_replacement( p, region, now, &created ) )
            return false;
        remember( created );
        return true;
    }

    void constrained_triangulation::remember( std::span<const index_t> created )
    {
        for ( const index_t t : created ) m_changed.push_back( { t, vertices_of( t ) } );
    }

    void constrained_triangulation::restore_delaunay()
    {
        const std::size_t limit = delaunay::max_flip_checks( m_tr );
        for ( std::size_t checks = 0; !m_changed.empty() && checks < limit; ++checks )
        {
            const auto [ t, v ] = m_changed.back();
            m_changed.pop_back();
            if ( !m_tr.alive( t ) || m_tr.is_ghost( t ) || vertices_of( t ) != v ) continue;
            for ( std::size_t i = 0; i < 4; ++i )
                if ( flip( t, i ) ) break;
        }
        m_changed.clear();
    }

    bool constrained_triangulation::flip( index_t t, std::size_t i )
    {
        const auto f = delaunay::inner_face_at( m_tr, t, i );
        if ( !f || !delaunay::violates_delaunay( m_tr, *f ) || m_kept.has_face( f->vertices ) ) return false;
        const auto flip = delaunay::find_flip( m_tr, *f,
                                               { [ this ]( index_t a, index_t b )
                                                 {
                                                     return m_kept.has_edge( a, b );
                                                 },
                                                 [ this ]( const triple& g )
                                                 {
                                                     return m_kept.has_face( g );
                                                 },
                                                 []( const triple&, const triple& )
                                                 {
                                                     return false;
                                                 } } );
        return flip && replace( flip->old(), flip->now() );
    }
} // namespace tetramesh::constrained
