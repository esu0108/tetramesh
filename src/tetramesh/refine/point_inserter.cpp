#include "tetramesh/refine/point_inserter.hpp"

#include "tetramesh/geometry/point_store.hpp"

#include <algorithm>

namespace tetramesh::refine
{
    using geometry::point_kind;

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

    point_inserter::point_inserter( refinement_state& state, constraint_table& constraints,
                                    const splittable_constraints& splittable, work_queue& created,
                                    current_region region )
        : m_state( state ), m_mesh( state.mesh ), m_created( created ), m_region( region ),
          m_editor( m_mesh, constraints, splittable, region.in_round() ? &region.get()->access : nullptr ),
          m_points( m_mesh, region.get() )
    {
        if ( state.floor.has_local() ) m_editor.set_feature_size( &state.floor.feature_size(), &state.field );
    }

    point_inserter::attempt point_inserter::insert_interior( const vec& p, index_t start, bool check_encroachment )
    {
        if ( !m_points.available( point_kind::interior ) )
        {
            m_region.defer( deferral::next_round );
            return { insert_outcome::foreign };
        }
        const index_t v = m_points.add_interior( p );
        if ( v == invalid_index ) return { insert_outcome::rejected };
        return insert( v, start, { .encroachment = check_encroachment }, m_counts.interior_points );
    }

    point_inserter::attempt point_inserter::insert_on_segment( std::uint64_t k, const input_segment& segment, double t,
                                                               std::span<const index_t> facets )
    {
        if ( !m_points.available( point_kind::segment ) )
        {
            m_region.defer( deferral::sequential );
            return { insert_outcome::foreign };
        }
        const auto [ u, v ] = edge_vertices( k );
        const index_t start = tetrahedron_with( { u, v } );
        const index_t p = m_points.add_on_segment( segment, t );
        if ( p == invalid_index || start == invalid_index ) return refuse( p );
        return insert( p, start, { .encroachment = false, .facets = facets, .subsegment = k },
                       m_counts.segment_points );
    }

    point_inserter::attempt point_inserter::insert_on_facet( const triple& f, index_t facet, const facet_position& at,
                                                             bool check_encroachment )
    {
        if ( !m_points.available( point_kind::facet ) )
        {
            m_region.defer( deferral::sequential );
            return { insert_outcome::foreign };
        }
        const index_t start = tetrahedron_with( { f[ 0 ], f[ 1 ], f[ 2 ] } );
        const index_t p = m_points.add_on_facet( at );
        if ( p == invalid_index || start == invalid_index ) return refuse( p );
        return insert(
            p, start,
            { .encroachment = check_encroachment, .faces = false, .facets = std::span<const index_t>( &facet, 1 ) },
            m_counts.facet_points );
    }

    point_inserter::attempt point_inserter::insert( index_t p, index_t start, const checks& how, std::size_t& counter )
    {
        m_state.options.progress.check();
        const bool interior = m_mesh.tr().store().is_interior( p );
        insert_request r;
        r.point = p;
        r.start = start;
        r.check_encroachment = how.encroachment;
        r.check_faces = how.faces;
        r.crossable_facets = how.facets;
        r.splitting_edge = how.subsegment;
        const auto floor = [ & ]
        {
            return m_state.floor.at( m_mesh.position( p ), start, purpose() );
        };
        r.floor = floor;
        const insert_outcome outcome = m_editor.insert( r,
                                                        [ this ]( index_t t )
                                                        {
                                                            m_created.push_created( t );
                                                        } );
        if ( outcome == insert_outcome::foreign )
            m_region.defer( interior ? deferral::next_round : deferral::sequential );
        if ( outcome != insert_outcome::inserted ) return { outcome };
        ++counter;
        m_state.options.progress.advance();
        spend( 1 );
        return { outcome, p };
    }

    point_inserter::attempt point_inserter::refuse( index_t p )
    {
        if ( p != invalid_index ) m_points.remove_last();
        ++m_counts.rejected;
        return { insert_outcome::rejected };
    }

    index_t point_inserter::tetrahedron_with( std::initializer_list<index_t> vertices )
    {
        m_mesh.tr().star( *vertices.begin(), m_around );
        for ( index_t t : m_around )
        {
            const auto& tv = m_mesh.tr().tet( t ).v;
            if ( std::all_of( vertices.begin(), vertices.end(),
                              [ & ]( index_t x )
                              {
                                  return has_vertex( tv, x );
                              } ) )
                return t;
        }
        return invalid_index;
    }

    void point_inserter::restore_delaunay( std::span<const index_t> tetrahedra )
    {
        m_editor.restore_delaunay(
            tetrahedra,
            [ this ]( index_t t )
            {
                m_created.push_created( t );
            },
            m_state.options.threads );
    }

    step_counts point_inserter::counts() const
    {
        step_counts c = m_counts;
        c.rejected += m_editor.rejected();
        c.unsplittable += m_editor.below_floor();
        c.flips += m_editor.flips();
        return c;
    }
} // namespace tetramesh::refine
