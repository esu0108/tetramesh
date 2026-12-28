#include "tetramesh/refine/constraint_steps.hpp"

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
    using support::sorted;

    result<void> constraint_steps::split_next()
    {
        if ( const auto k = m_context.queue.pop_edge() ) return visit_subsegment( k->key, k->tetrahedron );
        if ( const auto f = m_context.queue.pop_face() ) return visit_subfacet( f->key, f->tetrahedron );
        return {};
    }

    result<void> constraint_steps::visit_subsegment( std::uint64_t k, index_t near )
    {
        if ( !m_context.splittable( k ) ) return {};
        const auto [ u, v ] = edge_vertices( k );
        if ( !m_region.owns( u ) || !m_region.owns( v ) || m_inserter.budget() == 0 )
        {
            m_left.edges.push_back( k );
            return {};
        }
        if ( !m_context.encroached.edge_encroached( u, v, near ) ) return {};
        if ( auto r = split_subsegment( k ); !r ) return r;
        if ( m_region.take_deferral() != deferral::none ) m_left.edges.push_back( k );
        return {};
    }

    result<void> constraint_steps::visit_subfacet( const triple& f, index_t near )
    {
        if ( !m_context.splittable( f ) ) return {};
        if ( !m_region.owns( f ) || m_inserter.budget() == 0 )
        {
            m_left.faces.push_back( f );
            return {};
        }
        if ( !m_context.encroached.face_encroached( f, near ) ) return {};
        if ( auto r = split_subfacet( f ); !r ) return r;
        if ( m_region.take_deferral() != deferral::none ) m_left.faces.push_back( f );
        return {};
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

    result<void> constraint_steps::split_subsegment( std::uint64_t k )
    {
        const auto [ u, v ] = edge_vertices( k );
        if ( !m_region.owns( u ) || !m_region.owns( v ) )
        {
            m_region.defer( deferral::sequential );
            return {};
        }
        const geometry::point_store& store = m_state.mesh.tr().store();
        const input_segment segment = *m_context.constraints.find_edge( k );
        const double pu = segment_parameter( store, u, segment );
        const double pv = segment_parameter( store, v, segment );
        if ( !std::isfinite( pu ) || !std::isfinite( pv ) )
            return std::unexpected(
                error{ error_code::internal_error, "refine: subsegment endpoint is not on its segment" } );
        const double low = std::min( pu, pv ), high = std::max( pu, pv );
        const double segment_length =
            length( sub( m_state.mesh.position( segment[ 1 ] ), m_state.mesh.position( segment[ 0 ] ) ) );
        const double t = geometry::quantize_lnc_parameter( split_parameter( low, high, segment_length ) );
        if ( !( t > low && t < high ) ||
             m_state.edge_length( k ) < 2 * m_state.floor.of_constraint( { u, v }, m_inserter.purpose() ) )
        {
            ++m_counts.unsplittable;
            m_context.skipped.insert( k );
            return {};
        }
        return insert_in_subsegment( k, segment, t );
    }

    result<void> constraint_steps::insert_in_subsegment( std::uint64_t k, const input_segment& segment, double t )
    {
        const splittable_constraints::split_in_progress in_progress( m_context.splittable, k );
        const std::vector<index_t> facets = facets_at( k, segment );
        point_inserter::attempt attempt = m_inserter.insert_on_segment( k, segment, t, facets );
        while ( attempt.outcome == insert_outcome::encroaches )
        {
            const std::vector<std::uint64_t> first = m_inserter.encroached_edges(); // A copy: the splits change it.
            if ( const auto split = split_subsegments( first, 0.0 ); !split ) return std::unexpected( split.error() );
            if ( m_region.deferred() ) return {};
            attempt = m_inserter.insert_on_segment( k, segment, t, facets );
        }
        if ( attempt.outcome != insert_outcome::inserted )
        {
            if ( attempt.outcome != insert_outcome::foreign ) m_context.skipped.insert( k );
            return {};
        }
        const index_t p = attempt.id;
        if ( m_region.in_round() )
            m_region.get()->chain_points.push_back( { segment, t, p } );
        else
            m_state.chains.add( { segment, t, p } );
        const auto [ u, v ] = edge_vertices( k );
        m_context.queue.push( edge_key( u, p ) );
        m_context.queue.push( edge_key( p, v ) );
        return {};
    }

    std::vector<index_t> constraint_steps::facets_at( std::uint64_t k, const input_segment& segment )
    {
        const auto [ u, v ] = edge_vertices( k );
        std::vector<index_t> facets;
        m_state.mesh.finite_edge_star( u, v, m_around );
        for ( index_t t : m_around )
            for ( index_t w : opposite_edge( m_state.mesh.tr().tet( t ).v, u, v ) )
            {
                const index_t* facet = m_context.constraints.find_face( sorted( { u, v, w } ) );
                if ( facet == nullptr || std::find( facets.begin(), facets.end(), *facet ) != facets.end() ) continue;
                // Only the facets that have the segment as a side.
                if ( m_state.facets.borders( *facet, segment ) ) facets.push_back( *facet );
            }
        return facets;
    }

    result<bool> constraint_steps::split_subsegments( std::span<const std::uint64_t> edges, double min_length )
    {
        bool any = false;
        for ( const std::uint64_t k : edges )
        {
            if ( !m_context.splittable( k ) || m_state.edge_length( k ) < min_length ) continue;
            if ( auto r = split_subsegment( k ); !r ) return std::unexpected( r.error() );
            any = true;
            if ( m_region.deferred() ) break;
        }
        return any;
    }

    result<void> constraint_steps::split_subfacet( const triple& f )
    {
        if ( !m_region.owns( f ) )
        {
            m_region.defer( deferral::sequential );
            return {};
        }
        const index_t facet = *m_context.constraints.find_face( f );
        if ( m_state.circumradius( f ) <
             m_state.floor.of_constraint( { f[ 0 ], f[ 1 ], f[ 2 ] }, m_inserter.purpose() ) )
        {
            give_up( f );
            ++m_counts.unsplittable;
            return {};
        }
        const vec center = m_state.circumcenter( f );
        const auto split = split_encroached_sides( f, center );
        if ( !split ) return std::unexpected( split.error() );
        if ( *split || m_region.deferred() ) return {};
        facet_position at = m_state.facets.locate( facet, center );
        if ( at.inside && geometry::quantize_facet_parameters( at.parameters.t, at.parameters.s ) )
            return insert_in_facet( f, facet, at );
        // A round does not keep the chains up to date.
        if ( m_region.in_round() )
        {
            m_region.defer( deferral::sequential );
            return {};
        }
        return split_side_beyond( f, at, center );
    }

    result<bool> constraint_steps::split_encroached_sides( const triple& f, const vec& center )
    {
        bool split = false;
        for ( std::size_t e = 0; e < 3; ++e )
        {
            const index_t x = f[ e ], y = f[ ( e + 1 ) % 3 ];
            const std::uint64_t k = edge_key( x, y );
            if ( !m_context.splittable( k ) || !m_context.encroached.encroaches( center, x, y ) ) continue;
            if ( auto r = split_subsegment( k ); !r ) return std::unexpected( r.error() );
            split = true;
        }
        return split;
    }

    result<void> constraint_steps::split_side_beyond( const triple& f, const facet_position& at, const vec& center )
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
            const vec origin = m_state.mesh.position( chain->segment[ 0 ] );
            const vec d = sub( m_state.mesh.position( chain->segment[ 1 ] ), origin );
            const double dd = dot( d, d );
            if ( !( dd > 0 ) ) continue;
            const std::uint64_t k =
                chain->subsegment_at( std::clamp( dot( sub( center, origin ), d ) / dd, 0.0, 1.0 ) );
            const auto [ x, y ] = edge_vertices( k );
            if ( m_context.splittable( k ) && m_context.encroached.encroaches( center, x, y ) )
                return split_subsegment( k );
        }
        give_up( f );
        ++m_counts.unsplittable;
        return {};
    }

    result<void> constraint_steps::insert_in_facet( const triple& f, index_t facet, const facet_position& at,
                                                    bool check_encroachment )
    {
        switch ( m_inserter.insert_on_facet( f, facet, at, check_encroachment ).outcome )
        {
        case insert_outcome::inserted:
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
        const std::vector<std::uint64_t> edges = m_inserter.encroached_edges(); // A copy: the splits change it.
        const auto split = split_subsegments( edges, 0.0 );
        if ( !split ) return std::unexpected( split.error() );
        if ( m_region.deferred() ) return {};
        if ( *split )
            m_context.queue.push( f );
        else
            give_up( f );
        return {};
    }
} // namespace tetramesh::refine
