#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/delaunay/triangulation_detail.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;
    using support::edge_key;
    using support::triple;

    namespace
    {
        bool contains_vertex( const std::array<index_t, 4>& v, index_t x )
        {
            return v[ 0 ] == x || v[ 1 ] == x || v[ 2 ] == x || v[ 3 ] == x;
        }
    } // namespace

    // The search of find_cavity(). A step returns false to end it: the reason is in m_out
    // or m_error.
    class triangulation::cavity_search
    {
    public:
        cavity_search( const triangulation& tr, index_t p, face_predicate is_constraint, face_predicate can_cross,
                       edge_predicate is_constraint_edge, const search_region* region )
            : m_tr( tr ), m_store( tr.m_store ), m_p( p ), m_is_constraint( is_constraint ), m_can_cross( can_cross ),
              m_is_constraint_edge( is_constraint_edge ), m_region( region ),
              m_nearest_first( region != nullptr && !can_cross ),
              m_coordinates_decide( m_store.has_planes() && m_store.is_interior( p ) ), m_must( scratch().must ),
              m_in( scratch().in ), m_on_boundary( scratch().vertices )
        {
        }

        result<cavity> run( index_t start )
        {
            if ( walk( start ) && collect_containing() && grow() && shrink() ) collect_boundary();
            if ( m_error ) return std::move( *m_error );
            return std::move( m_out );
        }

    private:
        using tet_face = std::pair<index_t, std::size_t>;
        enum class neighbor_state
        {
            outside, ///< stays out of the cavity
            joins,
            foreign, ///< would join, but may not be visited
            waits    ///< joins once its face is attached to the removed ones
        };

        bool walk( index_t start );
        bool collect_containing();
        bool grow();
        void expand_later( index_t t );
        index_t next_to_expand();
        neighbor_state classify( index_t x, std::size_t i, index_t nb );
        bool retry_waiting( bool& progress );
        bool shrink();
        void collect_members();
        void find_enclosed( std::vector<index_t>& drop );
        bool check_boundary_face( index_t x, std::size_t i, std::vector<index_t>& drop );
        void find_edges_between();
        bool remove( std::vector<index_t>& drop );
        void collect_boundary();

        [[nodiscard]] index_t neighbor( index_t t, std::size_t i ) const { return m_tr.m_tets[ t ].neighbor( i ); }
        [[nodiscard]] triple face( index_t t, std::size_t i ) const
        {
            return support::inward_face( m_tr.m_tets[ t ].v, i );
        }
        [[nodiscard]] sign side( const triple& f ) const
        {
            return geometry::orient3d( m_store, f[ 0 ], f[ 1 ], f[ 2 ], m_p );
        }
        // Whether p is inside the circumsphere of t, which is no ghost.
        [[nodiscard]] bool joins_by_sphere( index_t t ) const
        {
            if ( !m_coordinates_decide ) return m_tr.in_conflict( t, m_p );
            const std::array<index_t, 4>& v = m_tr.m_tets[ t ].v;
            if ( const sign s = geometry::insphere( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ], m_p ); s != sign::zero )
                return s == sign::positive;
            const auto at = [ this ]( index_t x )
            {
                return m_store.approx( x );
            };
            const sign s = geometry::insphere( at( v[ 0 ] ), at( v[ 1 ] ), at( v[ 2 ] ), at( v[ 3 ] ), at( m_p ) );
            return s != sign::zero ? s == sign::positive : m_tr.in_conflict( t, m_p );
        }
        [[nodiscard]] bool visitable( index_t t ) const { return m_region == nullptr || m_region->contains( t ); }
        [[nodiscard]] bool contains_point( index_t t ) const
        {
            if ( m_tr.is_ghost( t ) ) return false;
            for ( std::size_t i = 0; i < 4; ++i )
                if ( side( face( t, i ) ) == sign::negative ) return false;
            return true;
        }
        [[nodiscard]] static bool is_infinite( const triple& f )
        {
            return f[ 0 ] == infinite_vertex || f[ 1 ] == infinite_vertex || f[ 2 ] == infinite_vertex;
        }

        bool stop_foreign()
        {
            m_out.foreign = true;
            return false;
        }
        bool stop_blocked( const triple& f )
        {
            m_out.blocked = true;
            m_out.blocking_face = f;
            return false;
        }
        bool fail( error_code code, const char* message )
        {
            m_error.emplace( error{ code, message } );
            return false;
        }

        // A face of the facet p lies on is removed only if it shares an edge with one
        // already removed, so that the removed part stays connected.
        void remove_subfacet( const triple& f )
        {
            m_removed_faces.push_back( support::sorted( f ) );
            for ( std::size_t e = 0; e < 3; ++e ) m_removed_edges.push_back( edge_key( f[ e ], f[ ( e + 1 ) % 3 ] ) );
        }
        [[nodiscard]] bool is_removed( const triple& f ) const
        {
            return std::find( m_removed_faces.begin(), m_removed_faces.end(), support::sorted( f ) ) !=
                   m_removed_faces.end();
        }
        [[nodiscard]] bool attached( const triple& f ) const
        {
            for ( std::size_t e = 0; e < 3; ++e )
            {
                const index_t a = f[ e ], b = f[ ( e + 1 ) % 3 ];
                if ( std::find( m_removed_edges.begin(), m_removed_edges.end(), edge_key( a, b ) ) !=
                         m_removed_edges.end() &&
                     !( m_is_constraint_edge && m_is_constraint_edge( a, b ) ) )
                    return true;
            }
            return false;
        }

        // A tetrahedron of the cavity, and which of its neighbors are in it too.
        struct member
        {
            index_t t;
            std::array<bool, 4> joined;
        };

        const triangulation& m_tr;
        const geometry::point_store& m_store;
        index_t m_p;
        face_predicate m_is_constraint;
        face_predicate m_can_cross;
        edge_predicate m_is_constraint_edge;
        const search_region* m_region;
        // Whether grow() starts where it is most likely to leave the region. Not if there are faces
        // to cross: the order decides which of them are removed, and must not depend on the region.
        bool m_nearest_first;
        // Whether the rounded coordinates decide what the tolerance leaves open. The ids would keep
        // thin tetrahedra between p and the surface out, even if p is far inside their spheres.
        bool m_coordinates_decide;

        cavity m_out;
        std::optional<error> m_error;
        mark_set& m_must; ///< the tetrahedra containing p
        mark_set& m_in;   ///< the cavity
        mark_set& m_on_boundary;
        index_t m_containing = invalid_index; ///< where the walk ended
        std::vector<index_t> m_stack;
        // Tetrahedra of the cavity whose neighbors are still to be checked.
        struct open_tetrahedron
        {
            index_t t;
            double distance; ///< to the bounds of the region, if m_nearest_first
        };
        std::vector<open_tetrahedron> m_open;
        std::vector<member> m_members;
        std::vector<std::uint64_t> m_boundary_edges;
        std::vector<tet_face> m_waiting;
        std::vector<std::uint64_t> m_removed_edges;
        std::vector<triple> m_removed_faces;
    };

    result<triangulation::cavity> triangulation::find_cavity( index_t p, index_t start, face_predicate is_constraint,
                                                              face_predicate can_cross,
                                                              edge_predicate is_constraint_edge,
                                                              const search_region* region ) const
    {
        if ( p >= m_store.size() || start >= m_tets.size() || !alive( start ) || is_ghost( start ) )
            return error{ error_code::invalid_input, "find_cavity: bad point or start tetrahedron" };
        return cavity_search( *this, p, is_constraint, can_cross, is_constraint_edge, region ).run( start );
    }

    // 1. Walks to a tetrahedron containing p.
    bool triangulation::cavity_search::walk( index_t start )
    {
        index_t t = start;
        std::uint64_t rng = 0x9E3779B97F4A7C15ull ^ m_p;
        for ( std::size_t steps = 0;; ++steps )
        {
            if ( steps > 4 * m_tr.m_tets.size() + 64 )
                return fail( error_code::internal_error, "find_cavity: walk did not terminate" );
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            std::size_t exit_face = 4; // 4: none
            for ( std::size_t k = 0; k < 4 && exit_face == 4; ++k )
            {
                const std::size_t i = ( rng + k ) & 3u;
                if ( side( face( t, i ) ) == sign::negative ) exit_face = i;
            }
            if ( exit_face == 4 ) break;
            const triple f = face( t, exit_face );
            if ( m_is_constraint( f ) ) return stop_blocked( f );
            const index_t nb = neighbor( t, exit_face );
            if ( !visitable( nb ) ) return stop_foreign();
            if ( m_tr.is_ghost( nb ) ) return stop_blocked( f );
            t = nb;
        }
        m_containing = t;
        return true;
    }

    // 2. All tetrahedra containing p: it may lie on a face or an edge.
    bool triangulation::cavity_search::collect_containing()
    {
        m_in.reset();
        m_must.reset();
        m_stack.assign( 1, m_containing );
        m_must.insert( m_containing );
        while ( !m_stack.empty() )
        {
            const index_t x = m_stack.back();
            m_stack.pop_back();
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t nb = neighbor( x, i );
                if ( m_must.count( nb ) ) continue;
                const bool ghost = m_tr.is_ghost( nb );
                const bool joins = ghost ? side( face( x, i ) ) == sign::zero : contains_point( nb );
                if ( !joins ) continue;
                if ( !visitable( nb ) ) return stop_foreign();
                m_must.insert( nb );
                if ( !ghost ) m_stack.push_back( nb );
            }
        }
        // p at a vertex is detected by check_boundary_face().
        for ( index_t x : m_must.items )
            if ( contains_vertex( m_tr.m_tets[ x ].v, m_p ) )
                return fail( error_code::invalid_input, "find_cavity: point already inserted" );
        for ( index_t x : m_must.items ) m_in.insert( x );
        return true;
    }

    // 3. Adds the tetrahedra in conflict with p.
    bool triangulation::cavity_search::grow()
    {
        for ( index_t x : m_must.items )
        {
            if ( m_tr.is_ghost( x ) ) continue;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const triple f = face( x, i );
                if ( m_must.count( neighbor( x, i ) ) && m_is_constraint( f ) ) remove_subfacet( f );
            }
        }
        m_stack.assign( m_must.items.begin(), m_must.items.end() );
        std::sort( m_stack.begin(), m_stack.end() ); // The order in the set depends on the library.
        for ( const index_t t : m_stack ) expand_later( t );
        for ( bool progress = true; progress; )
        {
            progress = false;
            while ( !m_open.empty() )
            {
                const index_t x = next_to_expand();
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t nb = neighbor( x, i );
                    if ( m_in.count( nb ) ) continue;
                    switch ( classify( x, i, nb ) )
                    {
                    case neighbor_state::outside:
                        break;
                    case neighbor_state::foreign:
                        return stop_foreign();
                    case neighbor_state::waits:
                        m_waiting.push_back( { x, i } );
                        break;
                    case neighbor_state::joins:
                        m_in.insert( nb );
                        expand_later( nb );
                        break;
                    }
                }
            }
            if ( !retry_waiting( progress ) ) return false;
        }
        return true;
    }

    void triangulation::cavity_search::expand_later( index_t t )
    {
        if ( m_tr.is_ghost( t ) ) return;
        double distance = geometry::bounding_box::inf;
        if ( m_nearest_first )
            for ( const index_t v : m_tr.m_tets[ t ].v )
            {
                const point3d& q = m_store.approx( v );
                const auto& [ lo, hi ] = m_region->bounds;
                for ( std::size_t k = 0; k < 3; ++k )
                    distance = std::min( { distance, q[ k ] - lo[ k ], hi[ k ] - q[ k ] } );
            }
        m_open.push_back( { t, distance } );
    }

    index_t triangulation::cavity_search::next_to_expand()
    {
        if ( m_nearest_first )
            std::swap( m_open.back(), *std::ranges::min_element( m_open, {}, &open_tetrahedron::distance ) );
        const index_t t = m_open.back().t;
        m_open.pop_back();
        return t;
    }

    // What happens to nb, the neighbor of x across face i.
    triangulation::cavity_search::neighbor_state triangulation::cavity_search::classify( index_t x, std::size_t i,
                                                                                         index_t nb )
    {
        if ( m_tr.is_ghost( nb ) ) return neighbor_state::outside;
        const triple f = face( x, i );
        const bool constraint = m_is_constraint( f );
        if ( !visitable( nb ) )
        {
            const bool stays_out = constraint ? !( m_can_cross && m_can_cross( f ) ) : !joins_by_sphere( nb );
            return stays_out ? neighbor_state::outside : neighbor_state::foreign;
        }
        if ( !constraint ) return joins_by_sphere( nb ) ? neighbor_state::joins : neighbor_state::outside;
        if ( !m_can_cross || !m_can_cross( f ) || side( f ) != sign::zero ) return neighbor_state::outside;
        if ( geometry::incircle_coplanar( m_store, f[ 0 ], f[ 1 ], f[ 2 ], m_p ) != sign::positive &&
             !joins_by_sphere( nb ) )
            return neighbor_state::outside;
        if ( !attached( f ) ) return neighbor_state::waits;
        remove_subfacet( f );
        return neighbor_state::joins;
    }

    bool triangulation::cavity_search::retry_waiting( bool& progress )
    {
        std::vector<tet_face> retry;
        retry.swap( m_waiting );
        for ( const auto& [ x, i ] : retry )
        {
            const index_t nb = neighbor( x, i );
            if ( m_in.count( nb ) ) continue;
            if ( !visitable( nb ) ) return stop_foreign();
            const triple f = face( x, i );
            if ( !attached( f ) )
            {
                m_waiting.push_back( { x, i } );
                continue;
            }
            remove_subfacet( f );
            m_in.insert( nb );
            expand_later( nb );
            progress = true;
        }
        return true;
    }

    // 4. Removes tetrahedra until p sees every boundary face and no vertex is enclosed.
    bool triangulation::cavity_search::shrink()
    {
        collect_members();
        std::vector<index_t> drop;
        find_enclosed( drop );
        for ( const auto& [ x, joined ] : m_members )
            for ( std::size_t i = 0; i < 4; ++i )
                if ( !joined[ i ] && !check_boundary_face( x, i, drop ) ) return false;
        if ( drop.empty() ) return true;
        find_edges_between();
        // Removing tetrahedra encloses nothing new: those around a vertex or an edge are connected
        // by faces, so that it is on the boundary once some of them are gone.
        while ( !drop.empty() )
            if ( !remove( drop ) ) return false;
        collect_members();
        return true;
    }

    // Replaces the list by the tetrahedra to be removed next: those with a new boundary face that p
    // does not see.
    bool triangulation::cavity_search::remove( std::vector<index_t>& drop )
    {
        std::vector<index_t> removed;
        for ( const index_t x : drop )
            if ( m_in.erase( x ) ) removed.push_back( x ); // a tetrahedron can be listed twice
        drop.clear();
        for ( const index_t x : removed )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t nb = neighbor( x, i );
                if ( !m_in.count( nb ) ) continue;
                if ( !check_boundary_face( nb, m_tr.m_tets[ x ].neighbor_face( i ), drop ) ) return false;
            }
        return true;
    }

    void triangulation::cavity_search::collect_members()
    {
        m_members.clear();
        for ( index_t x : m_in.items )
        {
            if ( !m_in.count( x ) ) continue;
            member m{ x, {} };
            for ( std::size_t i = 0; i < 4; ++i ) m.joined[ i ] = m_in.count( neighbor( x, i ) );
            m_members.push_back( m );
        }
    }

    // Tetrahedra with a vertex, constraint edge or constraint face inside the cavity.
    void triangulation::cavity_search::find_enclosed( std::vector<index_t>& drop )
    {
        m_on_boundary.reset();
        for ( const auto& [ x, joined ] : m_members )
            for ( std::size_t i = 0; i < 4; ++i )
                if ( !joined[ i ] )
                    for ( index_t w : face( x, i ) ) m_on_boundary.add( w );

        // Sorted once needed.
        m_boundary_edges.clear();
        const auto on_boundary = [ & ]( std::uint64_t edge )
        {
            if ( m_boundary_edges.empty() )
            {
                for ( const auto& [ x, joined ] : m_members )
                    for ( std::size_t i = 0; i < 4; ++i )
                    {
                        if ( joined[ i ] ) continue;
                        const triple f = face( x, i );
                        for ( std::size_t e = 0; e < 3; ++e )
                            if ( f[ e ] < f[ ( e + 1 ) % 3 ] )
                                m_boundary_edges.push_back( edge_key( f[ e ], f[ ( e + 1 ) % 3 ] ) );
                    }
                std::sort( m_boundary_edges.begin(), m_boundary_edges.end() );
            }
            return std::binary_search( m_boundary_edges.begin(), m_boundary_edges.end(), edge );
        };
        // A constraint face with the cavity on both sides.
        const auto encloses_face = [ & ]( const member& m )
        {
            for ( std::size_t i = 0; i < 4 && !m_tr.is_ghost( m.t ); ++i )
            {
                if ( !m.joined[ i ] ) continue;
                const triple f = face( m.t, i );
                if ( !is_infinite( f ) && m_is_constraint( f ) && !is_removed( f ) ) return true;
            }
            return false;
        };
        const auto encloses_edge = [ & ]( const member& m )
        {
            const auto& v = m_tr.m_tets[ m.t ].v;
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j )
                {
                    // The faces at the edge are opposite the other two vertices.
                    const std::size_t k = first_other( i, j );
                    if ( !m.joined[ k ] || !m.joined[ 6 - i - j - k ] ) continue;
                    if ( v[ i ] != infinite_vertex && v[ j ] != infinite_vertex &&
                         m_is_constraint_edge( v[ i ], v[ j ] ) && !on_boundary( edge_key( v[ i ], v[ j ] ) ) )
                        return true;
                }
            return false;
        };
        for ( const member& m : m_members )
        {
            if ( m_must.count( m.t ) ) continue;
            const auto& v = m_tr.m_tets[ m.t ].v;
            const bool encloses_vertex = !m_on_boundary.count( v[ 0 ] ) || !m_on_boundary.count( v[ 1 ] ) ||
                                         !m_on_boundary.count( v[ 2 ] ) || !m_on_boundary.count( v[ 3 ] );
            // Most tetrahedra have too few for a constraint.
            const std::size_t n = m_store.count_possibly_constrained( v );
            if ( encloses_vertex || ( n >= 3 && encloses_face( m ) ) ||
                 ( n >= 2 && m_is_constraint_edge && encloses_edge( m ) ) )
                drop.push_back( m.t );
        }
    }

    // Adds x to the list if p does not see its boundary face i.
    bool triangulation::cavity_search::check_boundary_face( index_t x, std::size_t i, std::vector<index_t>& drop )
    {
        const triple f = face( x, i );
        // The new ghost is checked by replace_tetrahedra().
        if ( is_infinite( f ) || side( f ) == sign::positive ) return true;
        if ( m_must.count( x ) )
            return fail( error_code::invalid_input,
                         "find_cavity: the point coincides with a vertex or cannot be connected" );
        drop.push_back( x );
        return true;
    }

    void triangulation::cavity_search::find_edges_between()
    {
        if ( !m_is_constraint_edge ) return;
        const auto add_edges_of = [ & ]( const triple& f )
        {
            const int axis = geometry::projection_axis( m_store, f[ 0 ], f[ 1 ], f[ 2 ] );
            for ( std::size_t e = 0; e < 3; ++e )
            {
                const index_t a = f[ e ], b = f[ ( e + 1 ) % 3 ], c = f[ ( e + 2 ) % 3 ];
                const sign s = geometry::orient2d_dropped( m_store, a, b, m_p, axis );
                if ( s != sign::zero && s != geometry::orient2d_dropped( m_store, a, b, c, axis ) &&
                     m_is_constraint_edge( a, b ) )
                    m_out.edges_between.push_back( { a, b } );
            }
        };
        for ( const auto& [ x, joined ] : m_members )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( joined[ i ] ) continue;
                const triple f = face( x, i );
                if ( !is_infinite( f ) && m_is_constraint( f ) && side( f ) == sign::zero ) add_edges_of( f );
            }
    }

    void triangulation::cavity_search::collect_boundary()
    {
        std::sort( m_members.begin(), m_members.end(),
                   []( const member& a, const member& b )
                   {
                       return a.t < b.t;
                   } );
        m_out.tets.reserve( m_members.size() );
        m_out.boundary.reserve( 2 * m_members.size() + 2 );
        for ( const auto& [ x, joined ] : m_members )
        {
            m_out.tets.push_back( x );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( joined[ i ] ) continue;
                const index_t nb = neighbor( x, i );
                const triple f = face( x, i );
                const bool settled = !m_in.was_erased( nb ) && !m_tr.is_ghost( nb ) && !m_is_constraint( f );
                m_out.boundary.push_back( { f, x, settled } );
            }
        }
    }

    result<std::vector<index_t>> triangulation::commit_cavity( index_t p, const cavity& c, region_context* region )
    {
        if ( c.blocked || c.foreign ) return error{ error_code::invalid_input, "commit_cavity: blocked cavity" };
        std::vector<std::array<index_t, 4>> new_tets;
        new_tets.reserve( c.boundary.size() );
        for ( const auto& b : c.boundary )
        {
            std::array<index_t, 4> v = m_tets[ b.owner ].v;
            const auto apex = std::ranges::find_if( v,
                                                    [ & ]( index_t x )
                                                    {
                                                        return support::place_of( b.face, x ) == 3;
                                                    } );
            if ( apex == v.end() )
                return error{ error_code::invalid_input, "commit_cavity: face is not a face of its owner" };
            *apex = p;
            new_tets.push_back( v );
        }
        std::vector<index_t> created;
        const bool has_ghosts = std::any_of( c.tets.begin(), c.tets.end(),
                                             [ & ]( index_t t )
                                             {
                                                 return is_ghost( t );
                                             } );
        auto r = has_ghosts ? replace_tetrahedra( c.tets, new_tets, &created, region )
                            : replace_by_star( p, c, new_tets, created, region );
        if ( !r ) return r.error();
        if ( m_vertex_of_point.size() <= p )
            m_vertex_of_point.resize( static_cast<std::size_t>( p ) + 1, invalid_index );
        m_vertex_of_point[ p ] = p;
        ++( region != nullptr ? region->inserted : m_stats.inserted_points );
        return created;
    }

    std::span<const index_t> triangulation::last_cavity_vertices()
    {
        if ( !m_cavity_vertices_valid )
        {
            m_cavity_vertices.clear();
            for ( const boundary_face& b : m_boundary )
                for ( index_t v : b.v )
                    if ( v != m_last_inserted && v != infinite_vertex ) m_cavity_vertices.push_back( v );
            std::sort( m_cavity_vertices.begin(), m_cavity_vertices.end() );
            m_cavity_vertices.erase( std::unique( m_cavity_vertices.begin(), m_cavity_vertices.end() ),
                                     m_cavity_vertices.end() );
            m_cavity_vertices_valid = true;
        }
        return m_cavity_vertices;
    }
} // namespace tetramesh::delaunay
