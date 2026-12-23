#include "tetramesh/optimize/smoother.hpp"

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/editing/triangle_chart.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace tetramesh::optimize
{
    using geometry::point_kind;

    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();

        // Parts of the way to a target that are tried.
        constexpr std::array<double, 4> steps{ 1.0, 0.5, 0.25, 0.125 };
    } // namespace

    bool smoother::movable( index_t v ) const
    {
        const point_kind k = m_mesh.tr.store().kind( v );
        return k == point_kind::interior ||
               ( m_context.options.boundary_smoothing && ( k == point_kind::segment || k == point_kind::facet ) );
    }

    bool smoother::smooth( index_t t )
    {
        const tetrahedron_vertices v = m_mesh.tr.tet( t ).v;
        return std::any_of( v.begin(), v.end(),
                            [ & ]( index_t x )
                            {
                                return movable( x ) && smooth_vertex( x );
                            } );
    }

    bool smoother::smooth_vertex( index_t v )
    {
        if ( m_context.attempts.vertex_would_fail( v ) ) return false;
        return m_context.try_once(
            [ & ]
            {
                return m_mesh.tr.store().kind( v ) == point_kind::interior ? smooth_interior( v )
                                                                           : smooth_on_boundary( v );
            },
            [ & ]
            {
                m_context.attempts.vertex_failed( v );
            } );
    }

    void smoother::rate_star()
    {
        m_rated.clear();
        for ( index_t t : m_star ) m_rated.push_back( { m_measure.quality( m_mesh.tr.tet( t ).v ), t } );
        m_budget.reset();
    }

    double smoother::star_quality( index_t v, const vec& p, double cutoff )
    {
        const auto moved = [ & ]( index_t t )
        {
            const auto& tv = m_mesh.tr.tet( t ).v;
            auto c = m_mesh.corners( tv );
            for ( std::size_t k = 0; k < 4; ++k )
                if ( tv[ k ] == v ) c[ k ] = p;
            return c;
        };
        double worst = infinity;
        for ( index_t t : m_star )
        {
            worst = std::min( worst, m_measure.quality( moved( t ), cutoff ) );
            if ( worst <= cutoff ) return worst;
        }
        if ( !m_measure.has_limits() ) return worst;
        if ( !m_budget ) m_budget = m_measure.budget_of( m_star );
        limit_budget after;
        for ( index_t t : m_star )
        {
            after.add( m_measure.excess( moved( t ), m_mesh.region[ t ] ) );
            if ( !after.within( *m_budget ) ) return -1;
        }
        return worst;
    }

    std::vector<vec> smoother::smoothing_targets( index_t v ) const
    {
        vec sum{ 0, 0, 0 };
        std::size_t count = 0;
        for ( index_t t : m_star )
            for ( index_t x : m_mesh.tr.tet( t ).v )
                if ( x != v )
                {
                    sum = add( sum, m_mesh.position( x ) );
                    ++count;
                }
        const index_t worst = std::min_element( m_rated.begin(), m_rated.end(),
                                                []( const rated_tetrahedron& a, const rated_tetrahedron& b )
                                                {
                                                    return a.quality < b.quality;
                                                } )
                                  ->t;
        std::vector<vec> targets{ scale( sum, 1.0 / static_cast<double>( count ) ) };

        // The apex of the regular tetrahedron on the face opposite v.
        std::array<vec, 3> f{};
        std::size_t k = 0;
        for ( index_t x : m_mesh.tr.tet( worst ).v )
            if ( x != v ) f[ k++ ] = m_mesh.position( x );
        const vec centroid = scale( add( add( f[ 0 ], f[ 1 ] ), f[ 2 ] ), 1.0 / 3.0 );
        const vec normal = cross( sub( f[ 1 ], f[ 0 ] ), sub( f[ 2 ], f[ 0 ] ) );
        const double l = length( normal );
        if ( !( l > 0 ) ) return targets;
        vec up = scale( normal, 1.0 / l );
        if ( dot( up, sub( m_mesh.position( v ), centroid ) ) < 0 ) up = scale( up, -1.0 );
        const double edge =
            ( length( sub( f[ 1 ], f[ 0 ] ) ) + length( sub( f[ 2 ], f[ 1 ] ) ) + length( sub( f[ 0 ], f[ 2 ] ) ) ) /
            3.0;
        targets.push_back( add( centroid, scale( up, std::sqrt( 2.0 / 3.0 ) * edge ) ) );
        return targets;
    }

    void smoother::sort_worst_first()
    {
        std::sort( m_rated.begin(), m_rated.end() );
        for ( std::size_t k = 0; k < m_rated.size(); ++k ) m_star[ k ] = m_rated[ k ].t;
    }

    bool smoother::star_is_positive() const
    {
        const auto positive = [ & ]( index_t t )
        {
            return m_mesh.is_positive( m_mesh.tr.tet( t ).v );
        };
        return std::all_of( m_star.begin(), m_star.end(), positive ) &&
               std::all_of( m_unmeshed.begin(), m_unmeshed.end(), positive );
    }

    bool smoother::interior_star( index_t v )
    {
        m_mesh.tr.star_with_ghosts( v, m_star );
        m_unmeshed.clear();
        return std::all_of( m_star.begin(), m_star.end(),
                            [ & ]( index_t t )
                            {
                                return m_mesh.usable( t ) && m_context.owns( t );
                            } );
    }

    bool smoother::smooth_interior( index_t v )
    {
        if ( !interior_star( v ) ) return false;
        const vec from = m_mesh.position( v );
        rate_star();
        const std::vector<vec> targets = smoothing_targets( v );
        sort_worst_first();
        const double before = m_rated.front().quality;
        vec best = from;
        double best_quality = before;
        for ( const vec& target : targets )
            for ( const double step : steps )
            {
                const vec p = add( from, scale( sub( target, from ), step ) );
                const double q = star_quality( v, p, best_quality );
                if ( q > best_quality )
                {
                    best_quality = q;
                    best = p;
                }
            }
        if ( !( best_quality > before ) ) return false;
        const auto move = [ & ]( const vec& p )
        {
            return delaunay::point_editor( m_mesh.tr ).move_interior( v, p );
        };
        if ( !move( best ) ) return false;
        if ( !star_is_positive() )
        {
            ( void )move( from );
            return false;
        }
        m_context.touch( m_star );
        ++m_context.counts.smoothed;
        return true;
    }

    // The parameters of a vertex on its segment (t) or facet (t, s).
    struct smoother::boundary_chart
    {
        bool on_segment = false;
        triangle_chart plane; // a segment uses e1 only
        triangle_parameters now;
        double low = 0, high = 1;

        [[nodiscard]] triangle_parameters project( const vec& p ) const
        {
            if ( on_segment ) return { dot( sub( p, plane.origin ), plane.e1 ) / plane.g11, 0 };
            return plane.project( p );
        }
        // To the nearest valid parameters; false if there are none.
        bool make_valid( triangle_parameters& p ) const
        {
            if ( !std::isfinite( p.t ) || !std::isfinite( p.s ) ) return false;
            if ( !on_segment ) return geometry::quantize_facet_parameters( p.t, p.s );
            const double margin = 0.01 * ( high - low );
            p.t = geometry::quantize_lnc_parameter( std::clamp( p.t, low + margin, high - margin ) );
            return low < p.t && p.t < high;
        }
        bool move( delaunay::point_editor& points, index_t v, const triangle_parameters& p ) const
        {
            return on_segment ? points.move_on_segment( v, p.t ) : points.move_on_facet( v, p.t, p.s );
        }
    };

    bool smoother::boundary_star( index_t v )
    {
        m_mesh.tr.star_with_ghosts( v, m_around );
        m_star.clear();
        m_unmeshed.clear();
        for ( index_t t : m_around )
        {
            const auto& tv = m_mesh.tr.tet( t ).v;
            if ( m_mesh.tr.is_ghost( t ) )
            {
                const std::size_t infinite = support::place_of( tv, delaunay::infinite_vertex );
                if ( !m_constraints.is_constraint( support::inward_face( tv, infinite ) ) ) return false;
                continue;
            }
            if ( !m_context.owns( t ) ) return false;
            ( m_mesh.meshed[ t ] ? m_star : m_unmeshed ).push_back( t );
        }
        return !m_star.empty();
    }

    std::optional<smoother::boundary_chart> smoother::segment_chart_of( index_t v ) const
    {
        const geometry::point_store& store = m_mesh.tr.store();
        const auto q = store.segment_point( v );
        const input_segment segment{ q.a, q.b };
        boundary_chart c;
        c.on_segment = true;
        c.plane = triangle_chart( m_mesh.position( q.a ), m_mesh.position( q.b ), m_mesh.position( q.a ) );
        c.now = { q.t, 0 };
        // Between the neighbors on the segment.
        c.low = -1;
        c.high = 2;
        for ( const auto* tets : { &m_star, &m_unmeshed } )
            for ( index_t t : *tets )
                for ( index_t x : m_mesh.tr.tet( t ).v )
                {
                    if ( x == v || !m_constraints.has_edge( edge_key( v, x ) ) ) continue;
                    const double u = segment_parameter( store, x, segment );
                    if ( !std::isfinite( u ) ) return std::nullopt;
                    if ( u < c.now.t ) c.low = std::max( c.low, u );
                    if ( u > c.now.t ) c.high = std::min( c.high, u );
                }
        if ( !( c.low >= 0 && c.high <= 1 && c.low < c.now.t && c.now.t < c.high ) ) return std::nullopt;
        return c;
    }

    std::optional<smoother::boundary_chart> smoother::chart_of( index_t v ) const
    {
        const geometry::point_store& store = m_mesh.tr.store();
        if ( store.kind( v ) == point_kind::segment ) return segment_chart_of( v );
        const auto& q = store.facet_point_of( v );
        boundary_chart c;
        c.plane = triangle_chart( m_mesh.position( q.a ), m_mesh.position( q.b ), m_mesh.position( q.c ) );
        c.now = { q.t, q.s };
        return c;
    }

    bool smoother::smooth_on_boundary( index_t v )
    {
        if ( !boundary_star( v ) ) return false;
        const std::optional<boundary_chart> chart = chart_of( v );
        if ( !chart ) return false;
        rate_star();
        const std::vector<vec> targets = smoothing_targets( v );
        sort_worst_first();
        const double before = m_rated.front().quality;
        const triangle_parameters from = chart->now;
        triangle_parameters best = from;
        double best_quality = before;
        for ( const vec& target : targets )
        {
            const triangle_parameters to = chart->project( target );
            for ( const double step : steps )
            {
                triangle_parameters p{ from.t + step * ( to.t - from.t ), from.s + step * ( to.s - from.s ) };
                if ( !chart->make_valid( p ) || ( p.t == from.t && p.s == from.s ) ) continue;
                const double q = star_quality( v, chart->plane.position( p ), best_quality );
                if ( q > best_quality )
                {
                    best_quality = q;
                    best = p;
                }
            }
        }
        if ( !( best_quality > before ) ) return false;
        delaunay::point_editor points( m_mesh.tr );
        if ( !chart->move( points, v, best ) ) return false;
        if ( !star_is_positive() )
        {
            ( void )chart->move( points, v, from );
            return false;
        }
        m_context.touch( m_star );
        m_context.touch( m_unmeshed );
        ++m_context.counts.smoothed;
        ++m_context.counts.boundary_smoothed;
        return true;
    }
} // namespace tetramesh::optimize
