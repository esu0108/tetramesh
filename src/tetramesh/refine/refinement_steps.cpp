#include "tetramesh/refine/refinement_steps.hpp"

#include "tetramesh/geometry/point_store.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using geometry::point_kind;
    using support::sorted;

    step_counts& step_counts::operator+=( const step_counts& other ) noexcept
    {
        segment_points += other.segment_points;
        facet_points += other.facet_points;
        interior_points += other.interior_points;
        rejected += other.rejected;
        unsplittable += other.unsplittable;
        flips += other.flips;
        protected_skips += other.protected_skips;
        longest_edge_splits += other.longest_edge_splits;
        return *this;
    }

    void given_up::merge( const given_up& other )
    {
        m_edges.insert( other.m_edges.begin(), other.m_edges.end() );
        m_faces.insert( other.m_faces.begin(), other.m_faces.end() );
        m_tetrahedra.insert( other.m_tetrahedra );
        m_long_edge_tried.insert( other.m_long_edge_tried.begin(), other.m_long_edge_tried.end() );
    }

    refinement_steps::refinement_steps( refinement_state& state, round_region* region, std::size_t budget,
                                        const given_up* main )
        : m_state( state ), m_mesh( state.mesh ), m_region( region ),
          m_constraints( m_mesh, region != nullptr ? &region->changes : nullptr ),
          m_editor( m_mesh, m_constraints, region != nullptr ? &region->access : nullptr ),
          m_encroachment( state, m_constraints ), m_points( m_mesh.tr, region ), m_budget( budget ), m_given_up( main )
    {
        if ( state.floor.has_local() ) m_editor.set_feature_size( &state.floor.feature_size(), &state.field );
    }

    refinement_steps::refinement_steps( refinement_state& state ) : refinement_steps( state, nullptr, 0, nullptr ) {}

    refinement_steps::refinement_steps( refinement_steps& main, round_region& region, std::size_t budget )
        : refinement_steps( main.m_state, &region, budget, &main.m_given_up )
    {
    }

    step_counts refinement_steps::counts() const
    {
        step_counts c = m_counts;
        c.rejected += m_editor.rejected();
        c.unsplittable += m_editor.below_floor();
        c.flips += m_editor.flips();
        return c;
    }

    void refinement_steps::queue_constraints()
    {
        // Sorted: the order in the hash maps depends on the standard library.
        for ( const auto& [ k, segment ] : m_mesh.edges ) m_edge_queue.push_back( k );
        for ( const auto& [ f, facet ] : m_mesh.faces ) m_face_queue.push_back( f );
        std::sort( m_edge_queue.begin(), m_edge_queue.end() );
        std::sort( m_face_queue.begin(), m_face_queue.end() );
    }

    void refinement_steps::clear_queues()
    {
        m_tetrahedra.clear();
        m_face_queue.clear();
        m_edge_queue.clear();
    }

    void refinement_steps::queue_created( index_t t )
    {
        if ( m_mesh.tr.is_ghost( t ) ) return;
        const auto& v = m_mesh.tr.tet( t ).v;
        if ( m_mesh.meshed[ t ] ) m_tetrahedra.push_back( { t, v } );
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const triple f = sorted( support::inward_face( v, i ) );
            if ( m_constraints.has_face( f ) )
            {
                m_face_queue.push_back( f );
                m_encroachment.hint( f, t );
            }
            for ( std::size_t j = i + 1; j < 4; ++j )
            {
                const std::uint64_t k = edge_key( v[ i ], v[ j ] );
                if ( m_constraints.has_edge( k ) )
                {
                    m_edge_queue.push_back( k );
                    m_encroachment.hint( k, t );
                }
            }
        }
    }

    void refinement_steps::restore_delaunay( std::span<const index_t> tetrahedra )
    {
        m_editor.restore_delaunay( tetrahedra,
                                   [ this ]( index_t t )
                                   {
                                       queue_created( t );
                                   } );
    }

    result<void> refinement_steps::split_next_constraint()
    {
        if ( !m_edge_queue.empty() )
        {
            const std::uint64_t k = m_edge_queue.front();
            m_edge_queue.pop_front();
            if ( !splittable( k ) ) return {};
            const auto [ u, v ] = edge_vertices( k );
            if ( !owns( u ) || !owns( v ) || budget_left() == 0 )
            {
                m_left_edges.push_back( k );
                return {};
            }
            if ( !m_encroachment.edge_encroached( u, v ) ) return {};
            if ( auto r = split_segment( u, v ); !r ) return r;
            if ( deferred() ) m_left_edges.push_back( k );
            return {};
        }
        const triple f = m_face_queue.front();
        m_face_queue.pop_front();
        if ( !splittable( f ) ) return {};
        if ( !owns( f[ 0 ] ) || !owns( f[ 1 ] ) || !owns( f[ 2 ] ) || budget_left() == 0 )
        {
            m_left_faces.push_back( f );
            return {};
        }
        if ( !m_encroachment.face_encroached( f ) ) return {};
        if ( auto r = split_facet( f ); !r ) return r;
        if ( deferred() ) m_left_faces.push_back( f );
        return {};
    }

    insert_outcome refinement_steps::insert( index_t p, index_t start, const insertion& how )
    {
        const split_floor& floor = m_state.floor;
        const bool interior = m_mesh.tr.store().kind( p ) == point_kind::interior;
        insert_request r;
        r.point = p;
        r.start = start;
        r.check_encroachment = how.check_encroachment;
        r.check_faces = how.check_faces;
        r.crossable_facets = how.facets;
        r.splitting_edge = how.subsegment;
        r.floor = floor.global();
        r.local_factor = m_floor_ratio * floor.local_factor();
        r.floor_cap = m_floor_ratio * floor.local_cap( m_mesh.position( p ), start );
        const insert_outcome o = m_editor.insert( r,
                                                  [ this ]( index_t t )
                                                  {
                                                      queue_created( t );
                                                  } );
        if ( o == insert_outcome::foreign ) defer( !interior );
        return o;
    }

    index_t refinement_steps::insert_unhindered( const vec& p, index_t t )
    {
        const index_t v = m_points.add_interior( p );
        if ( v == invalid_index || insert( v, t, {} ) != insert_outcome::inserted ) return invalid_index;
        ++m_counts.interior_points;
        return v;
    }

    index_t refinement_steps::tetrahedron_with( std::initializer_list<index_t> vertices )
    {
        m_mesh.tr.star( *vertices.begin(), m_around );
        for ( index_t t : m_around )
        {
            const auto& tv = m_mesh.tr.tet( t ).v;
            if ( std::all_of( vertices.begin(), vertices.end(),
                              [ & ]( index_t x )
                              {
                                  return has_vertex( tv, x );
                              } ) )
                return t;
        }
        return invalid_index;
    }

    namespace
    {
        // Next to an end of the segment, at a power of two from it (Ruppert 1995):
        // segments that meet at a small angle are then split at the same distances and
        // stop encroaching on each other.
        double split_parameter( double low, double high, double segment_length )
        {
            const bool at_one_end = ( low == 0.0 ) != ( high == 1.0 );
            if ( !at_one_end || !( segment_length > 0 ) ) return 0.5 * ( low + high );
            const double half = 0.5 * ( ( high - low ) * segment_length );
            const double shell = std::exp2( std::round( std::log2( half ) ) );
            return low == 0.0 ? shell / segment_length : 1.0 - shell / segment_length;
        }
    } // namespace

    result<void> refinement_steps::split_segment( index_t u, index_t v )
    {
        const std::uint64_t k = edge_key( u, v );
        if ( !owns( u ) || !owns( v ) )
        {
            defer();
            return {};
        }
        const input_segment segment = *m_constraints.find_edge( k );
        const double pu = segment_parameter( m_mesh.tr.store(), u, segment );
        const double pv = segment_parameter( m_mesh.tr.store(), v, segment );
        if ( !std::isfinite( pu ) || !std::isfinite( pv ) )
            return error{ error_code::internal_error, "refine: subsegment endpoint is not on its segment" };
        const double low = std::min( pu, pv ), high = std::max( pu, pv );
        const double segment_length = length( sub( m_mesh.position( segment[ 1 ] ), m_mesh.position( segment[ 0 ] ) ) );
        const double t = geometry::quantize_lnc_parameter( split_parameter( low, high, segment_length ) );
        if ( !( t > low && t < high ) || m_state.edge_length( k ) < 2 * m_state.floor.at( { u, v }, m_floor_ratio ) )
        {
            ++m_counts.unsplittable;
            m_given_up.insert( k );
            return {};
        }
        if ( !m_points.available( point_kind::segment ) )
        {
            defer();
            return {};
        }
        const index_t start = tetrahedron_with( { u, v } );
        const index_t p = m_points.add_on_segment( segment, t );
        if ( p == invalid_index || start == invalid_index )
        {
            if ( p != invalid_index ) m_points.remove_last();
            m_given_up.insert( k );
            ++m_counts.rejected;
            return {};
        }
        const std::vector<index_t> facets = facets_at( u, v, segment );
        const insert_outcome o = insert( p, start, { .check_encroachment = false, .facets = facets, .subsegment = k } );
        if ( o != insert_outcome::inserted )
        {
            if ( o != insert_outcome::foreign ) m_given_up.insert( k );
            return {};
        }
        ++m_counts.segment_points;
        if ( m_region != nullptr )
            m_region->chain_points.push_back( { segment, t, p } );
        else
            m_state.chains.add( { segment, t, p } );
        m_edge_queue.push_back( edge_key( u, p ) );
        m_edge_queue.push_back( edge_key( p, v ) );
        return {};
    }

    std::vector<index_t> refinement_steps::facets_at( index_t u, index_t v, const input_segment& segment )
    {
        std::vector<index_t> facets;
        m_mesh.finite_edge_star( u, v, m_around );
        for ( index_t t : m_around )
            for ( index_t w : opposite_edge( m_mesh.tr.tet( t ).v, u, v ) )
            {
                const index_t* facet = m_constraints.find_face( sorted( { u, v, w } ) );
                if ( facet == nullptr || std::find( facets.begin(), facets.end(), *facet ) != facets.end() ) continue;
                // Only the facets that have the segment as a side.
                if ( m_state.facets.borders( *facet, segment ) ) facets.push_back( *facet );
            }
        return facets;
    }

    result<void> refinement_steps::split_facet( const triple& f )
    {
        if ( !owns( f[ 0 ] ) || !owns( f[ 1 ] ) || !owns( f[ 2 ] ) )
        {
            defer();
            return {};
        }
        const index_t facet = *m_constraints.find_face( f );
        if ( m_state.circumradius( f ) < m_state.floor.at( { f[ 0 ], f[ 1 ], f[ 2 ] }, m_floor_ratio ) )
        {
            give_up( f );
            ++m_counts.unsplittable;
            return {};
        }
        const vec center = m_state.circumcenter( f );
        const auto split = split_encroached_sides( f, center );
        if ( !split ) return split.error();
        if ( *split || deferred() ) return {};
        facet_position at = m_state.facets.locate( facet, center );
        if ( at.inside && geometry::quantize_facet_parameters( at.parameters.t, at.parameters.s ) )
            return insert_in_facet( f, facet, at );
        // A round does not keep the chains up to date.
        if ( m_region != nullptr )
        {
            defer();
            return {};
        }
        return split_side_beyond( f, at, center );
    }

    result<bool> refinement_steps::split_encroached_sides( const triple& f, const vec& center )
    {
        bool split = false;
        for ( std::size_t e = 0; e < 3; ++e )
        {
            const index_t x = f[ e ], y = f[ ( e + 1 ) % 3 ];
            if ( !splittable( edge_key( x, y ) ) || !m_encroachment.encroaches( center, x, y ) ) continue;
            if ( auto r = split_segment( x, y ); !r ) return r.error();
            split = true;
        }
        return split;
    }

    result<void> refinement_steps::split_side_beyond( const triple& f, const facet_position& at, const vec& center )
    {
        const auto [ a, b, c ] = at.triangle;
        const std::array<std::array<index_t, 2>, 3> sides{ { { a, c }, { a, b }, { b, c } } };
        const auto [ t, s ] = at.parameters;
        const std::array<double, 3> barycentric{ t, s, 1.0 - t - s };
        for ( std::size_t e = 0; e < 3; ++e )
        {
            if ( !( barycentric[ e ] <= 0 ) ) continue;
            const segment_chain* chain = m_state.chains.find( sides[ e ][ 0 ], sides[ e ][ 1 ] );
            if ( chain == nullptr ) continue;
            const vec origin = m_mesh.position( chain->segment[ 0 ] );
            const vec d = sub( m_mesh.position( chain->segment[ 1 ] ), origin );
            const double dd = dot( d, d );
            if ( !( dd > 0 ) ) continue;
            const std::uint64_t k =
                chain->subsegment_at( std::clamp( dot( sub( center, origin ), d ) / dd, 0.0, 1.0 ) );
            const auto [ x, y ] = edge_vertices( k );
            if ( splittable( k ) && m_encroachment.encroaches( center, x, y ) ) return split_segment( x, y );
        }
        give_up( f );
        ++m_counts.unsplittable;
        return {};
    }

    result<void> refinement_steps::insert_in_facet( const triple& f, index_t facet, const facet_position& at,
                                                    bool check_encroachment )
    {
        if ( !m_points.available( point_kind::facet ) )
        {
            defer();
            return {};
        }
        const index_t start = tetrahedron_with( { f[ 0 ], f[ 1 ], f[ 2 ] } );
        const index_t p = m_points.add_on_facet( at );
        if ( p == invalid_index || start == invalid_index )
        {
            if ( p != invalid_index ) m_points.remove_last();
            give_up( f );
            ++m_counts.rejected;
            return {};
        }
        switch ( insert( p, start,
                         { .check_encroachment = check_encroachment,
                           .check_faces = false,
                           .facets = std::span<const index_t>( &facet, 1 ) } ) )
        {
        case insert_outcome::inserted:
            ++m_counts.facet_points;
            return {};
        case insert_outcome::foreign:
            return {};
        case insert_outcome::blocked:
            ++m_counts.rejected;
            give_up( f );
            return {};
        case insert_outcome::rejected:
            give_up( f );
            return {};
        case insert_outcome::encroaches:
            break;
        }
        // Split the encroached subsegments instead (Shewchuk 1997).
        const std::vector<std::uint64_t> edges = m_editor.hit_edges(); // A copy: the splits change it.
        bool split = false;
        for ( const std::uint64_t k : edges )
        {
            if ( !splittable( k ) ) continue;
            const auto [ u, v ] = edge_vertices( k );
            if ( auto r = split_segment( u, v ); !r ) return r;
            if ( deferred() ) return {};
            split = true;
        }
        if ( split )
            m_face_queue.push_back( f );
        else
            give_up( f );
        return {};
    }

    result<void> refinement_steps::refine_tetrahedron( index_t t )
    {
        m_floor_ratio = m_state.too_large( t ) ? size_work_floor_ratio : 1.0;
        auto r = refine_bad_tetrahedron( { t, m_mesh.tr.tet( t ).v } );
        m_floor_ratio = 1.0;
        return r;
    }

    result<void> refinement_steps::refine_bad_tetrahedron( const queued_tetrahedron& q )
    {
        const vec center = m_state.circumcenter( q.v );
        if ( m_state.left_to_protection_pass( q.id, center ) )
        {
            m_given_up.insert( sorted( q.v ) );
            ++m_counts.protected_skips;
            return {};
        }
        if ( !m_points.available( point_kind::interior ) )
        {
            defer( false );
            return {};
        }
        const index_t p = m_points.add_interior( center );
        if ( p == invalid_index ) return give_up( q );
        switch ( insert( p, q.id, {} ) )
        {
        case insert_outcome::inserted:
            ++m_counts.interior_points;
            return {};
        case insert_outcome::foreign: // only in rounds: tried again later
            return {};
        case insert_outcome::rejected:
            return give_up( q );
        case insert_outcome::blocked:
            return split_blocking_face( q );
        case insert_outcome::encroaches:
            return split_encroached( q );
        }
        return {};
    }

    result<void> refinement_steps::split_blocking_face( const queued_tetrahedron& q )
    {
        const triple f = sorted( m_editor.blocking_face() );
        if ( !splittable( f ) ||
             ( !m_state.too_large( q.id ) && m_state.circumradius( f ) < 0.5 * m_state.shortest_edge( q.v ) ) )
            return give_up( q );
        m_tetrahedra.push_back( q ); // again after the split
        return split_facet( f );
    }

    result<void> refinement_steps::split_encroached( const queued_tetrahedron& q )
    {
        // A copy: the splits change it.
        const std::vector<std::uint64_t> edges = m_editor.hit_edges();
        const std::vector<triple> faces = m_editor.hit_faces();
        const double shortest = m_state.too_large( q.id ) ? 0.0 : m_state.shortest_edge( q.v );
        bool split = false;
        for ( const std::uint64_t k : edges )
        {
            if ( !splittable( k ) || m_state.edge_length( k ) < shortest ) continue;
            const auto [ u, v ] = edge_vertices( k );
            if ( auto r = split_segment( u, v ); !r ) return r;
            if ( deferred() ) return {};
            split = true;
        }
        if ( !split )
        {
            const auto f = std::find_if( faces.begin(), faces.end(),
                                         [ & ]( const triple& g )
                                         {
                                             return splittable( g ) && !( m_state.circumradius( g ) < 0.5 * shortest );
                                         } );
            if ( f == faces.end() ) return give_up( q );
            if ( auto r = split_facet( *f ); !r ) return r;
            if ( deferred() ) return {};
        }
        m_tetrahedra.push_back( q );
        return {};
    }

    result<void> refinement_steps::give_up( const queued_tetrahedron& q )
    {
        const tetrahedron_vertices key = sorted( q.v );
        if ( !m_state.too_large( q.id ) || !m_given_up.use_long_edge_try( key ) )
        {
            m_given_up.insert( key );
            return {};
        }
        auto r = split_longest_edge( q );
        // Deferred: the try is still to come.
        if ( deferred() ) m_given_up.return_long_edge_try( key );
        return r;
    }

    result<void> refinement_steps::split_longest_edge( const queued_tetrahedron& q )
    {
        m_tetrahedra.push_back( q ); // examined again if it survives
        const auto [ a, b ] = m_state.longest_edge( q.v );
        if ( m_constraints.has_edge( edge_key( a, b ) ) ) return split_segment( a, b );
        const vec midpoint = scale( add( m_mesh.position( a ), m_mesh.position( b ) ), 0.5 );
        const geometry::point_store& store = m_mesh.tr.store();
        if ( store.kind( a ) == point_kind::interior || store.kind( b ) == point_kind::interior )
            return insert_midpoint( q, midpoint );
        if ( !owns( a ) || !owns( b ) )
        {
            defer();
            return {};
        }
        // Between two subfacets of a facet: the midpoint becomes a point of the facet.
        const std::optional<triple> f = subfacet_at( a, b );
        if ( !f ) return insert_midpoint( q, midpoint );
        if ( m_given_up.contains( *f ) ) return {};
        const index_t facet = *m_constraints.find_face( *f );
        facet_position at = m_state.facets.locate( facet, midpoint );
        if ( !geometry::quantize_facet_parameters( at.parameters.t, at.parameters.s ) ) return {};
        return insert_in_facet( *f, facet, at, false );
    }

    std::optional<triple> refinement_steps::subfacet_at( index_t a, index_t b )
    {
        m_mesh.finite_edge_star( a, b, m_around );
        for ( index_t t : m_around )
            for ( index_t w : opposite_edge( m_mesh.tr.tet( t ).v, a, b ) )
                if ( const triple f = sorted( { a, b, w } ); m_constraints.has_face( f ) ) return f;
        return std::nullopt;
    }

    result<void> refinement_steps::insert_midpoint( const queued_tetrahedron& q, const vec& midpoint )
    {
        const auto insert_point = [ & ]( bool check_encroachment )
        {
            if ( !m_points.available( point_kind::interior ) )
            {
                defer( false );
                return insert_outcome::foreign;
            }
            const index_t p = m_points.add_interior( midpoint );
            if ( p == invalid_index ) return insert_outcome::rejected;
            const insert_outcome o = insert( p, q.id, { .check_encroachment = check_encroachment } );
            if ( o == insert_outcome::inserted )
            {
                ++m_counts.interior_points;
                ++m_counts.longest_edge_splits;
            }
            return o;
        };
        if ( insert_point( true ) != insert_outcome::encroaches ) return {};
        for ( const std::uint64_t k : m_editor.hit_edges() )
            if ( splittable( k ) )
            {
                const auto [ u, v ] = edge_vertices( k );
                return split_segment( u, v );
            }
        for ( const triple& f : m_editor.hit_faces() )
            if ( splittable( f ) ) return split_facet( triple( f ) );
        // All of them were given up: insert the point for the size anyway.
        if ( m_editor.hit_edges().empty() && m_state.is_current( q ) ) insert_point( false );
        return {};
    }

    void refinement_steps::ensure_slots()
    {
        m_mesh.ensure_slots();
        if ( m_state.floor.has_local() ) m_state.floor.feature_size().resize( m_mesh.tr.store().size(), 0.0 );
    }

    void refinement_steps::merge( refinement_steps& region )
    {
        round_region& r = *region.m_region;
        r.changes.apply_to( m_mesh );
        for ( const chain_point& p : r.chain_points ) m_state.chains.add( p );
        m_given_up.merge( region.m_given_up );
        m_tetrahedra.insert( m_tetrahedra.end(), region.m_tetrahedra.begin(), region.m_tetrahedra.end() );
        m_face_queue.insert( m_face_queue.end(), region.m_left_faces.begin(), region.m_left_faces.end() );
        m_edge_queue.insert( m_edge_queue.end(), region.m_left_edges.begin(), region.m_left_edges.end() );
        m_counts += region.counts();
    }
} // namespace tetramesh::refine
