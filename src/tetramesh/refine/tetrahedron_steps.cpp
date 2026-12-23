#include "tetramesh/refine/tetrahedron_steps.hpp"

#include "tetramesh/geometry/point_store.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <vector>

namespace tetramesh::refine
{
    using geometry::point_kind;
    using support::sorted;

    void tetrahedron_steps::leave_to_protection_pass( const queued_tetrahedron& q )
    {
        m_context.skipped.insert( sorted( q.v ) );
        ++m_counts.protected_skips;
    }

    result<void> tetrahedron_steps::refine( index_t t )
    {
        if ( m_state.too_large( t ) ) m_inserter.set_purpose( split_floor::to_meet( m_state.size_of( t ) ) );
        auto r = insert_circumcenter( { t, m_state.mesh.tr.tet( t ).v } );
        m_inserter.set_purpose( {} );
        return r;
    }

    result<void> tetrahedron_steps::insert_circumcenter( const queued_tetrahedron& q )
    {
        const vec center = m_state.circumcenter( q.v );
        if ( m_state.left_to_protection_pass( q.id, center ) )
        {
            leave_to_protection_pass( q );
            return {};
        }
        switch ( m_inserter.insert_interior( center, q.id ).outcome )
        {
        case insert_outcome::inserted:
        case insert_outcome::foreign:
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

    result<void> tetrahedron_steps::split_blocking_face( const queued_tetrahedron& q )
    {
        const triple f = sorted( m_inserter.blocking_face() );
        if ( !m_context.splittable( f ) ||
             ( !m_state.too_large( q.id ) && m_state.circumradius( f ) < 0.5 * m_state.shortest_edge( q.v ) ) )
            return give_up( q );
        m_context.queue.push( q );
        return m_constraints.split_subfacet( f );
    }

    result<void> tetrahedron_steps::split_encroached( const queued_tetrahedron& q )
    {
        // Copies: the splits change them.
        const std::vector<std::uint64_t> edges = m_inserter.encroached_edges();
        const std::vector<triple> faces = m_inserter.encroached_faces();
        const double shortest = m_state.too_large( q.id ) ? 0.0 : m_state.shortest_edge( q.v );
        const auto split = m_constraints.split_subsegments( edges, shortest );
        if ( !split ) return split.error();
        if ( !*split )
        {
            const auto f =
                std::find_if( faces.begin(), faces.end(),
                              [ & ]( const triple& g )
                              {
                                  return m_context.splittable( g ) && !( m_state.circumradius( g ) < 0.5 * shortest );
                              } );
            if ( f == faces.end() ) return give_up( q );
            if ( auto r = m_constraints.split_subfacet( *f ); !r ) return r;
        }
        // A deferred tetrahedron is tried again anyway.
        if ( !m_region.deferred() ) m_context.queue.push( q );
        return {};
    }

    result<void> tetrahedron_steps::give_up( const queued_tetrahedron& q )
    {
        const tetrahedron_vertices key = sorted( q.v );
        if ( !m_state.too_large( q.id ) || !m_context.skipped.use_long_edge_try( key ) )
        {
            m_context.skipped.insert( key );
            return {};
        }
        auto r = split_longest_edge( q );
        // Deferred: the try is still to come.
        if ( m_region.deferred() ) m_context.skipped.return_long_edge_try( key );
        return r;
    }

    result<void> tetrahedron_steps::split_longest_edge( const queued_tetrahedron& q )
    {
        m_context.queue.push( q );
        const auto [ a, b ] = m_state.longest_edge( q.v );
        if ( const std::uint64_t k = edge_key( a, b ); m_context.constraints.has_edge( k ) )
            return m_constraints.split_subsegment( k );
        const vec midpoint = scale( add( m_state.mesh.position( a ), m_state.mesh.position( b ) ), 0.5 );
        const geometry::point_store& store = m_state.mesh.tr.store();
        if ( store.kind( a ) == point_kind::interior || store.kind( b ) == point_kind::interior )
            return insert_midpoint( q, midpoint );
        if ( !m_region.owns( a ) || !m_region.owns( b ) )
        {
            m_region.defer( deferral::sequential );
            return {};
        }
        // Between two subfacets of a facet: the midpoint becomes a point of the facet.
        const std::optional<triple> f = subfacet_at( a, b );
        if ( !f ) return insert_midpoint( q, midpoint );
        if ( m_context.skipped.contains( *f ) ) return {};
        const index_t facet = *m_context.constraints.find_face( *f );
        facet_position at = m_state.facets.locate( facet, midpoint );
        if ( !geometry::quantize_facet_parameters( at.parameters.t, at.parameters.s ) ) return {};
        return m_constraints.insert_in_facet( *f, facet, at, false );
    }

    std::optional<triple> tetrahedron_steps::subfacet_at( index_t a, index_t b )
    {
        m_state.mesh.finite_edge_star( a, b, m_around );
        for ( index_t t : m_around )
            for ( index_t w : opposite_edge( m_state.mesh.tr.tet( t ).v, a, b ) )
                if ( const triple f = sorted( { a, b, w } ); m_context.constraints.has_face( f ) ) return f;
        return std::nullopt;
    }

    result<void> tetrahedron_steps::insert_midpoint( const queued_tetrahedron& q, const vec& midpoint )
    {
        insert_outcome outcome = m_inserter.insert_interior( midpoint, q.id ).outcome;
        if ( outcome == insert_outcome::encroaches )
        {
            for ( const std::uint64_t k : m_inserter.encroached_edges() )
                if ( m_context.splittable( k ) ) return m_constraints.split_subsegment( k );
            for ( const triple& f : m_inserter.encroached_faces() )
                if ( m_context.splittable( f ) ) return m_constraints.split_subfacet( triple( f ) );
            // All of them were given up. The size counts more than encroached subfacets.
            if ( !m_inserter.encroached_edges().empty() || !m_state.is_current( q ) ) return {};
            outcome = m_inserter.insert_interior( midpoint, q.id, false ).outcome;
        }
        if ( outcome == insert_outcome::inserted ) ++m_counts.longest_edge_splits;
        return {};
    }
} // namespace tetramesh::refine
