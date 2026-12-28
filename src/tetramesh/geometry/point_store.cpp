#include "tetramesh/geometry/point_store.hpp"

#include "tetramesh/numeric/interval.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace tetramesh::geometry
{
    using numeric::expansion;
    using numeric::interval;

    namespace
    {
        bool is_valid_parameter( double t, double step ) noexcept
        {
            if ( !( t > 0.0 && t < 1.0 ) ) return false;
            const double k = t / step; // exact
            return k == std::floor( k );
        }

        // Tiny coordinates become 0; nothing if one is too large or not finite.
        std::optional<point3d> storable( const point3d& p ) noexcept
        {
            point3d q = p;
            for ( double& x : q )
            {
                if ( !std::isfinite( x ) || std::fabs( x ) > max_abs_coordinate ) return std::nullopt;
                if ( std::fabs( x ) < min_abs_nonzero_coordinate ) x = 0.0;
            }
            return q;
        }

        // Bound of |approx - exact| for base + sum w (to - base).
        double enclosure_error( const point3d& base, std::initializer_list<std::pair<double, const point3d*>> terms,
                                const point3d& approx )
        {
            double e = 0.0;
            for ( std::size_t k = 0; k < 3; ++k )
            {
                interval r = interval::point( base[ k ] );
                for ( const auto& [ w, to ] : terms )
                    r = r + interval::point( w ) * numeric::difference( ( *to )[ k ], base[ k ] );
                if ( !r.is_finite() ) return std::numeric_limits<double>::infinity();
                e = std::max( { e, approx[ k ] - r.lo, r.hi - approx[ k ] } );
            }
            return numeric::next_up( e );
        }
    } // namespace

    double quantize_lnc_parameter( double t, double step ) noexcept
    {
        const double steps = 1.0 / step;
        double k = std::nearbyint( t * steps );
        if ( !( k >= 1.0 ) ) k = 1.0; // also for NaN
        if ( k > steps - 1.0 ) k = steps - 1.0;
        return k * step;
    }

    bool quantize_facet_parameters( double& t, double& s ) noexcept
    {
        if ( !std::isfinite( t ) || !std::isfinite( s ) || t < 0 || s < 0 || t + s > 1 ) return false;
        t = std::nearbyint( t / lnc_parameter_step ) * lnc_parameter_step;
        s = std::nearbyint( s / lnc_parameter_step ) * lnc_parameter_step;
        t = std::max( t, lnc_parameter_step );
        s = std::max( s, lnc_parameter_step );
        while ( !( t + s < 1.0 ) )
        {
            if ( t >= s )
            {
                t -= lnc_parameter_step;
            }
            else
            {
                s -= lnc_parameter_step;
            }
            if ( t < lnc_parameter_step || s < lnc_parameter_step ) return false;
        }
        return true;
    }

    point_store::point_store( std::span<const point3d> input_points, std::shared_ptr<const common_planes> planes )
        : m_input_count( input_points.size() ), m_planes( std::move( planes ) )
    {
        resize( m_input_count );
        for ( std::size_t i = 0; i < m_input_count; ++i )
        {
            const auto v = static_cast<index_t>( i );
            set( v, { .kind = point_kind::input,
                      .approx = input_points[ i ],
                      .uncertainty = has_planes() ? m_planes->error( v ) : 0.0 } );
        }
    }

    point_store::point_record point_store::record( index_t v ) const noexcept
    {
        return { m_kind[ v ], m_slot[ v ], m_approx[ v ], m_approx_error[ v ], m_uncertainty[ v ] };
    }

    void point_store::set( index_t v, const point_record& p ) noexcept
    {
        m_kind[ v ] = p.kind;
        m_slot[ v ] = p.slot;
        m_approx[ v ] = p.approx;
        m_approx_error[ v ] = p.approx_error;
        m_uncertainty[ v ] = p.uncertainty;
    }

    void point_store::resize( std::size_t n )
    {
        const point_record unused;
        m_kind.resize( n, unused.kind );
        m_slot.resize( n, unused.slot );
        m_approx.resize( n, unused.approx );
        m_approx_error.resize( n, unused.approx_error );
        m_uncertainty.resize( n, unused.uncertainty );
    }

    index_t point_store::push( const point_record& p )
    {
        const auto id = checked_index( size() );
        if ( !id ) return invalid_index;
        resize( size() + 1 );
        set( *id, p );
        return *id;
    }

    double point_store::largest_uncertainty( std::initializer_list<index_t> points ) const noexcept
    {
        double largest = 0;
        for ( const index_t v : points ) largest = std::max( largest, uncertainty( v ) );
        return largest;
    }

    affine_form point_store::form( index_t v ) const noexcept
    {
        switch ( m_kind[ v ] )
        {
        case point_kind::segment:
        {
            const lnc_point& q = m_segment[ m_slot[ v ] ];
            return { q.a, 1, { q.t, 0.0 }, { q.b, invalid_index } };
        }
        case point_kind::facet:
        {
            const facet_point& q = m_facet[ m_slot[ v ] ];
            return { q.a, 2, { q.t, q.s }, { q.b, q.c } };
        }
        default:
            return { v, 0, { 0.0, 0.0 }, { invalid_index, invalid_index } };
        }
    }

    exact_coordinates point_store::exact( index_t v ) const
    {
        const affine_form f = form( v );
        const point3d& a = m_approx[ f.base ];
        exact_coordinates r{ expansion( a[ 0 ] ), expansion( a[ 1 ] ), expansion( a[ 2 ] ) };
        for ( std::size_t k = 0; k < f.terms; ++k )
        {
            const point3d& b = m_approx[ f.to[ k ] ];
            const double w = f.coef[ k ];
            r[ 0 ] = r[ 0 ] + expansion::difference( b[ 0 ], a[ 0 ] ).scaled( w );
            r[ 1 ] = r[ 1 ] + expansion::difference( b[ 1 ], a[ 1 ] ).scaled( w );
            r[ 2 ] = r[ 2 ] + expansion::difference( b[ 2 ], a[ 2 ] ).scaled( w );
        }
        return r;
    }

    index_t point_store::add_explicit( const point3d& p )
    {
        const std::optional<point3d> q = storable( p );
        if ( !q ) return invalid_index;
        return push( { .kind = point_kind::interior, .approx = *q } );
    }

    bool point_store::move_interior( index_t v, const point3d& p ) noexcept
    {
        if ( v >= size() || m_kind[ v ] != point_kind::interior ) return false;
        const std::optional<point3d> q = storable( p );
        if ( !q ) return false;
        m_approx[ v ] = *q;
        return true;
    }

    bool point_store::move_segment_point( index_t v, double t )
    {
        if ( v >= size() || m_kind[ v ] != point_kind::segment ) return false;
        lnc_point& q = m_segment[ m_slot[ v ] ];
        auto p = segment_record( q.a, q.b, t );
        if ( !p ) return false;
        q.t = t;
        p->slot = m_slot[ v ];
        set( v, *p );
        return true;
    }

    bool point_store::move_facet_point( index_t v, double t, double s )
    {
        if ( v >= size() || m_kind[ v ] != point_kind::facet ) return false;
        facet_point& q = m_facet[ m_slot[ v ] ];
        auto p = facet_record( q.a, q.b, q.c, t, s );
        if ( !p ) return false;
        q.t = t;
        q.s = s;
        p->slot = m_slot[ v ];
        set( v, *p );
        return true;
    }

    std::optional<point_store::point_record> point_store::segment_record( index_t a, index_t b, double t ) const
    {
        if ( a >= size() || b >= size() || !is_explicit( a ) || !is_explicit( b ) ||
             !is_valid_parameter( t, fine_lnc_parameter_step ) )
            return std::nullopt;
        const point3d pa = m_approx[ a ];
        const point3d pb = m_approx[ b ];
        if ( pa == pb ) return std::nullopt;
        const point3d approx{ pa[ 0 ] + t * ( pb[ 0 ] - pa[ 0 ] ), pa[ 1 ] + t * ( pb[ 1 ] - pa[ 1 ] ),
                              pa[ 2 ] + t * ( pb[ 2 ] - pa[ 2 ] ) };
        return point_record{ .kind = point_kind::segment,
                             .approx = approx,
                             .approx_error = enclosure_error( pa, { { t, &pb } }, approx ),
                             .uncertainty = largest_uncertainty( { a, b } ) };
    }

    std::optional<point_store::point_record> point_store::facet_record( index_t a, index_t b, index_t c, double t,
                                                                        double s ) const
    {
        if ( a >= size() || b >= size() || c >= size() || !is_explicit( a ) || !is_explicit( b ) || !is_explicit( c ) )
            return std::nullopt;
        if ( !is_valid_parameter( t, lnc_parameter_step ) || !is_valid_parameter( s, lnc_parameter_step ) ||
             !( t + s < 1.0 ) )
            return std::nullopt;
        if ( projection_axis( *this, a, b, c ) < 0 ) return std::nullopt;
        const point3d pa = m_approx[ a ];
        const point3d pb = m_approx[ b ];
        const point3d pc = m_approx[ c ];
        const point3d approx{ pa[ 0 ] + t * ( pb[ 0 ] - pa[ 0 ] ) + s * ( pc[ 0 ] - pa[ 0 ] ),
                              pa[ 1 ] + t * ( pb[ 1 ] - pa[ 1 ] ) + s * ( pc[ 1 ] - pa[ 1 ] ),
                              pa[ 2 ] + t * ( pb[ 2 ] - pa[ 2 ] ) + s * ( pc[ 2 ] - pa[ 2 ] ) };
        return point_record{ .kind = point_kind::facet,
                             .approx = approx,
                             .approx_error = enclosure_error( pa, { { t, &pb }, { s, &pc } }, approx ),
                             .uncertainty = largest_uncertainty( { a, b, c } ) };
    }

    index_t point_store::add_implicit( index_t a, index_t b, double t )
    {
        auto p = segment_record( a, b, t );
        if ( !p ) return invalid_index;
        p->slot = static_cast<index_t>( m_segment.size() );
        const index_t id = push( *p );
        if ( id != invalid_index ) m_segment.push_back( { a, b, t } );
        return id;
    }

    index_t point_store::add_facet_point( index_t a, index_t b, index_t c, double t, double s )
    {
        auto p = facet_record( a, b, c, t, s );
        if ( !p ) return invalid_index;
        p->slot = static_cast<index_t>( m_facet.size() );
        const index_t id = push( *p );
        if ( id != invalid_index ) m_facet.push_back( { a, b, c, t, s } );
        return id;
    }

    index_t point_store::add_implicit_in( point_block& blk, index_t a, index_t b, double t )
    {
        if ( blk.next >= blk.end || blk.segment_next >= blk.segment_end ) return invalid_index;
        auto p = segment_record( a, b, t );
        if ( !p ) return invalid_index;
        p->slot = blk.segment_next++;
        m_segment[ p->slot ] = { a, b, t };
        set( blk.next, *p );
        return blk.next++;
    }

    index_t point_store::add_facet_point_in( point_block& blk, index_t a, index_t b, index_t c, double t, double s )
    {
        if ( blk.next >= blk.end || blk.facet_next >= blk.facet_end ) return invalid_index;
        auto p = facet_record( a, b, c, t, s );
        if ( !p ) return invalid_index;
        p->slot = blk.facet_next++;
        m_facet[ p->slot ] = { a, b, c, t, s };
        set( blk.next, *p );
        return blk.next++;
    }

    std::vector<point_block> point_store::reserve_blocks( std::span<const std::size_t> sizes,
                                                          std::span<const std::size_t> segment_sizes,
                                                          std::span<const std::size_t> facet_sizes )
    {
        std::vector<point_block> out;
        out.reserve( sizes.size() );
        std::size_t total = size();
        for ( const std::size_t n : sizes ) total += n;
        if ( !checked_index( total ) || total >= invalid_index - 1 )
            throw std::length_error( "point_store: too many points for 32-bit indices" );
        for ( const std::size_t n : sizes )
        {
            const auto first = static_cast<index_t>( size() );
            out.push_back( { first, first, static_cast<index_t>( first + n ) } );
            const std::size_t k = out.size() - 1;
            const std::size_t ns = k < segment_sizes.size() ? segment_sizes[ k ] : 0;
            const std::size_t nf = k < facet_sizes.size() ? facet_sizes[ k ] : 0;
            out.back().segment_next = static_cast<index_t>( m_segment.size() );
            m_segment.resize( m_segment.size() + ns, lnc_point{ 0, 0, 0.5 } );
            out.back().segment_end = static_cast<index_t>( m_segment.size() );
            out.back().facet_next = static_cast<index_t>( m_facet.size() );
            m_facet.resize( m_facet.size() + nf, facet_point{ 0, 0, 0, 0.25, 0.25 } );
            out.back().facet_end = static_cast<index_t>( m_facet.size() );
            resize( size() + n );
        }
        return out;
    }

    index_t point_store::add_explicit_in( point_block& b, const point3d& p ) noexcept
    {
        if ( b.next >= b.end ) return invalid_index;
        const std::optional<point3d> q = storable( p );
        if ( !q ) return invalid_index;
        set( b.next, { .kind = point_kind::interior, .approx = *q } );
        return b.next++;
    }

    void point_store::remove_last_in( point_block& b ) noexcept
    {
        if ( b.next == b.first ) return;
        const index_t id = --b.next;
        if ( m_kind[ id ] == point_kind::segment ) --b.segment_next;
        if ( m_kind[ id ] == point_kind::facet ) --b.facet_next;
        m_kind[ id ] = point_kind::unused;
    }

    void point_store::remove( index_t v ) noexcept
    {
        if ( v >= m_input_count && v < m_kind.size() ) m_kind[ v ] = point_kind::unused;
    }

    std::vector<index_t> point_store::compact()
    {
        std::vector<index_t> map( size(), invalid_index );
        std::size_t out = 0;
        for ( std::size_t v = 0; v < size(); ++v )
        {
            if ( m_kind[ v ] == point_kind::unused ) continue;
            map[ v ] = static_cast<index_t>( out );
            if ( out != v ) set( static_cast<index_t>( out ), record( static_cast<index_t>( v ) ) );
            ++out;
        }
        resize( out );
        // Blocks can leave unused records.
        std::vector<lnc_point> segment;
        std::vector<facet_point> facet;
        auto rename = [ &map ]( index_t v )
        {
            return v < map.size() ? map[ v ] : v;
        };
        for ( std::size_t v = 0; v < out; ++v )
        {
            if ( m_kind[ v ] == point_kind::segment )
            {
                lnc_point q = m_segment[ m_slot[ v ] ];
                q.a = rename( q.a );
                q.b = rename( q.b );
                m_slot[ v ] = static_cast<index_t>( segment.size() );
                segment.push_back( q );
            }
            else if ( m_kind[ v ] == point_kind::facet )
            {
                facet_point q = m_facet[ m_slot[ v ] ];
                q.a = rename( q.a );
                q.b = rename( q.b );
                q.c = rename( q.c );
                m_slot[ v ] = static_cast<index_t>( facet.size() );
                facet.push_back( q );
            }
        }
        m_segment = std::move( segment );
        m_facet = std::move( facet );
        return map;
    }

    void point_store::pop_back() noexcept
    {
        if ( size() <= m_input_count ) return;
        const point_kind k = m_kind.back();
        if ( k == point_kind::segment ) m_segment.pop_back();
        if ( k == point_kind::facet ) m_facet.pop_back();
        resize( size() - 1 );
    }
} // namespace tetramesh::geometry
