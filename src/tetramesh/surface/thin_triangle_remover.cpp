#include "tetramesh/surface/thin_triangle_remover.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <utility>

namespace tetramesh::surface
{
    using geometry::point3d;
    using support::triple;

    namespace
    {
        double radians( double degrees )
        {
            return degrees * std::numbers::pi / 180;
        }

        // In a group of thin triangles, the first removals hardly improve an angle, and can make
        // one a little smaller.
        constexpr double loss = 1.05;
    } // namespace

    thin_triangle_remover::thin_triangle_remover( const surface_mesh_view& input, const removal_limits& limits )
        : m_tolerance( limits.tolerance ), m_thin( 1 / std::tan( radians( limits.min_angle_deg ) ) ),
          m_sharp_cosine( std::cos( radians( limits.sharp_angle_deg ) ) ), m_surface( input ),
          m_kept( m_surface, input.surface_ids, m_sharp_cosine, m_tolerance )
    {
        for ( std::size_t t = 0; t < m_surface.triangle_count(); ++t )
            m_states.push_back( { 0, loss * cotangent( m_surface.triangle( static_cast<index_t>( t ) ) ) } );
    }

    void thin_triangle_remover::run()
    {
        // This ends: vertices can only be removed, and each exchange makes the worst of its two
        // triangles better. The limit is only for the time.
        constexpr int max_passes = 30;
        for ( int pass = 0; pass < max_passes; ++pass )
        {
            std::vector<std::pair<double, index_t>> thin;
            for ( std::size_t i = 0; i < m_surface.triangle_count(); ++i )
            {
                const auto t = static_cast<index_t>( i );
                if ( is_thin( t ) ) thin.emplace_back( cotangent( m_surface.triangle( t ) ), t );
            }
            std::ranges::sort( thin, std::greater{} );
            bool changed = false;
            for ( const auto& [ key, t ] : thin )
                if ( is_thin( t ) && improve( t ) ) changed = true;
            if ( !changed ) return;
        }
    }

    bool thin_triangle_remover::is_thin( index_t t ) const
    {
        return m_surface.has_triangle( t ) && cotangent( m_surface.triangle( t ) ) > m_thin;
    }

    double thin_triangle_remover::deviation() const
    {
        double largest = 0;
        for ( std::size_t t = 0; t < m_states.size(); ++t )
            if ( m_surface.has_triangle( static_cast<index_t>( t ) ) )
                largest = std::max( largest, m_states[ t ].deviation );
        return largest;
    }

    bool thin_triangle_remover::improve( index_t t )
    {
        const triple x = m_surface.triangle( t );
        std::vector<step> steps;
        const auto add = [ &steps ]( std::optional<step>&& s )
        {
            if ( s ) steps.push_back( std::move( *s ) );
        };
        for ( std::size_t i = 0; i < 3; ++i )
        {
            const index_t a = x[ ( i + 1 ) % 3 ], b = x[ ( i + 2 ) % 3 ];
            add( exchange( t, i ) );
            add( remove( a, b ) );
            add( remove( b, a ) );
        }
        std::ranges::stable_sort( steps, {}, &step::cotangent );
        for ( const step& s : steps )
        {
            if ( m_surface.has_conflicts( s.old, s.now ) ) continue;
            m_surface.replace( s.old, s.now );
            for ( const index_t u : s.old ) m_states[ u ] = s.state;
            return true;
        }
        return false;
    }

    std::optional<thin_triangle_remover::step> thin_triangle_remover::exchange( index_t t, std::size_t i ) const
    {
        const triple& x = m_surface.triangle( t );
        const index_t c = x[ i ], a = x[ ( i + 1 ) % 3 ], b = x[ ( i + 2 ) % 3 ];
        if ( m_kept.contains( a, b ) ) return std::nullopt;
        const index_t u = m_surface.neighbor( t, a, b );
        if ( u == invalid_index ) return std::nullopt;
        const triple& y = m_surface.triangle( u );
        const index_t d = y[ ( support::place_of( y, a ) + 1 ) % 3 ];
        if ( d == c || m_surface.has_edge( c, d ) || m_kept.contains( c, d ) ) return std::nullopt;
        const auto moved = exchange_displacement( m_surface.point( a ), m_surface.point( b ), m_surface.point( c ),
                                                  m_surface.point( d ) );
        if ( !moved ) return std::nullopt;
        auto s = make_step( { t, u }, { { c, a, d }, { d, b, c } }, *moved );
        // Small gains could need many steps.
        constexpr double gain = 0.95;
        if ( !s || !( s->cotangent < gain * largest_cotangent( s->old ) ) ) return std::nullopt;
        return s;
    }

    std::optional<thin_triangle_remover::step> thin_triangle_remover::remove( index_t v, index_t target ) const
    {
        if ( m_kept.has_vertex( v ) ) return std::nullopt;
        const std::vector<index_t> ring = m_surface.ring_of( v, target );
        if ( ring.size() < 3 ) return std::nullopt;
        // The new edges and triangles must not exist already, elsewhere on the surface.
        if ( ring.size() == 3 && m_surface.has_face( ring[ 0 ], ring[ 1 ], ring[ 2 ] ) ) return std::nullopt;
        for ( std::size_t i = 2; i + 1 < ring.size(); ++i )
            if ( m_surface.has_edge( target, ring[ i ] ) || m_kept.contains( target, ring[ i ] ) ) return std::nullopt;
        std::vector<point3d> points;
        for ( const index_t w : ring ) points.push_back( m_surface.point( w ) );
        const auto moved = removal_displacement( m_surface.point( v ), points );
        if ( !moved ) return std::nullopt;
        std::vector<triple> now;
        for ( std::size_t i = 1; i + 1 < ring.size(); ++i ) now.push_back( { target, ring[ i ], ring[ i + 1 ] } );
        const auto around = m_surface.triangles_at( v );
        return make_step( { around.begin(), around.end() }, std::move( now ), *moved );
    }

    std::optional<thin_triangle_remover::step> thin_triangle_remover::make_step( std::vector<index_t> old,
                                                                                 std::vector<triple> now,
                                                                                 const displacement& moved ) const
    {
        triangle_state state = m_states[ old.front() ];
        for ( const index_t t : old )
        {
            state.deviation = std::max( state.deviation, m_states[ t ].deviation );
            state.worst = std::max( state.worst, m_states[ t ].worst );
        }
        state.deviation += moved.distance;
        if ( !( state.deviation <= m_tolerance ) ) return std::nullopt;
        double largest = cotangent( now.front() );
        for ( const triple& t : now )
        {
            const point3d n = geometry::triangle_normal( m_surface.point( t[ 0 ] ), m_surface.point( t[ 1 ] ),
                                                         m_surface.point( t[ 2 ] ) );
            if ( !( geometry::dot( n, moved.normal ) > m_sharp_cosine * geometry::length( n ) ) ) return std::nullopt;
            largest = std::max( largest, cotangent( t ) );
        }
        if ( !( largest <= state.worst ) ) return std::nullopt;
        // Several small losses must not add up.
        state.worst = std::min( state.worst, loss * largest );
        return step{ std::move( old ), std::move( now ), largest, state };
    }

    double thin_triangle_remover::cotangent( const triple& t ) const
    {
        const point3d &a = m_surface.point( t[ 0 ] ), &b = m_surface.point( t[ 1 ] ), &c = m_surface.point( t[ 2 ] );
        return std::max(
            { geometry::cotangent( a, b, c ), geometry::cotangent( b, c, a ), geometry::cotangent( c, a, b ) } );
    }

    double thin_triangle_remover::largest_cotangent( const std::vector<index_t>& triangles ) const
    {
        double largest = cotangent( m_surface.triangle( triangles.front() ) );
        for ( const index_t t : triangles ) largest = std::max( largest, cotangent( m_surface.triangle( t ) ) );
        return largest;
    }
} // namespace tetramesh::surface
