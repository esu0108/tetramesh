#include "tetramesh/constrained/segment_recovery.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    namespace
    {
        using geometry::point3d;

        using geometry::add;
        using geometry::cross;
        using geometry::dot;
        using geometry::length;
        using geometry::scale;
        using geometry::sub;

        double dist( const point3d& a, const point3d& b )
        {
            return length( sub( a, b ) );
        }
        point3d lerp( const point3d& a, const point3d& b, double t )
        {
            return add( a, scale( sub( b, a ), t ) );
        }

        // Infinite for collinear points.
        double circumradius( const point3d& p, const point3d& q, const point3d& r )
        {
            const double area2 = length( geometry::triangle_normal( p, q, r ) ); // twice the area
            if ( !( area2 > 0.0 ) ) return HUGE_VAL;
            return dist( p, q ) * dist( q, r ) * dist( r, p ) / ( 2.0 * area2 );
        }

        // Buffers of reference_point().
        struct walk_scratch
        {
            std::vector<index_t> queue;
            std::vector<std::uint32_t> mark;
            std::uint32_t epoch = 0;
        };

        // The vertex in the diametral ball of uv with the largest circle through all three.
        index_t reference_point( const delaunay::triangulation& tr, index_t u, index_t v, walk_scratch& ws )
        {
            const auto& s = tr.store();
            const point3d p1 = s.approx( u ), p2 = s.approx( v );
            const point3d c = scale( add( p1, p2 ), 0.5 );
            const double r = 0.5 * dist( p1, p2 );
            const double r2 = r * r;

            std::vector<index_t>& queue = ws.queue;
            tr.star( u, queue );
            if ( ws.mark.size() < tr.slot_count() ) ws.mark.resize( tr.slot_count(), 0 );
            if ( ++ws.epoch == 0 )
            {
                std::fill( ws.mark.begin(), ws.mark.end(), 0u );
                ws.epoch = 1;
            }
            const std::uint32_t epoch = ws.epoch;
            for ( index_t t : queue ) ws.mark[ t ] = epoch;
            index_t best = invalid_index;
            double best_radius = -1.0;
            for ( std::size_t k = 0; k < queue.size(); ++k )
            {
                const auto& t = tr.tet( queue[ k ] );
                for ( index_t w : t.v )
                {
                    if ( w == u || w == v || w == delaunay::infinite_vertex ) continue;
                    const point3d d = sub( s.approx( w ), c );
                    if ( dot( d, d ) >= r2 ) continue;
                    const double cr = circumradius( p1, p2, s.approx( w ) );
                    if ( cr > best_radius )
                    {
                        best_radius = cr;
                        best = w;
                    }
                }
                for ( index_t e : t.adj )
                {
                    const index_t n = e >> 2;
                    if ( tr.is_ghost( n ) || ws.mark[ n ] == epoch ) continue;
                    // The bounding box of n against the ball.
                    const auto& nt = tr.tet( n );
                    double dd = 0.0;
                    for ( std::size_t axis = 0; axis < 3; ++axis )
                    {
                        double lo = HUGE_VAL, hi = -HUGE_VAL;
                        for ( index_t w : nt.v )
                        {
                            const double x = s.approx( w )[ axis ];
                            lo = std::min( lo, x );
                            hi = std::max( hi, x );
                        }
                        const double gap = c[ axis ] < lo ? lo - c[ axis ] : ( c[ axis ] > hi ? c[ axis ] - hi : 0.0 );
                        dd += gap * gap;
                    }
                    if ( dd > r2 ) continue;
                    ws.mark[ n ] = epoch;
                    queue.push_back( n );
                }
            }
            return best;
        }

        double angle_between( const point3d& a, const point3d& b )
        {
            return std::atan2( length( cross( a, b ) ), dot( a, b ) );
        }
    } // namespace

    std::vector<segment> segments_of_triangles( std::span<const index_t> triangles )
    {
        std::vector<segment> s;
        s.reserve( triangles.size() );
        for ( std::size_t t = 0; t + 2 < triangles.size(); t += 3 )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const index_t a = triangles[ t + k ];
                const index_t b = triangles[ t + ( k + 1 ) % 3 ];
                s.push_back( { std::min( a, b ), std::max( a, b ) } );
            }
        }
        std::sort( s.begin(), s.end(),
                   []( const segment& x, const segment& y )
                   {
                       return x.a != y.a ? x.a < y.a : x.b < y.b;
                   } );
        s.erase( std::unique( s.begin(), s.end(),
                              []( const segment& x, const segment& y )
                              {
                                  return x.a == y.a && x.b == y.b;
                              } ),
                 s.end() );
        return s;
    }

    bool chain_is_recovered( const delaunay::triangulation& tr, const segment_chain& chain )
    {
        for ( std::size_t k = 0; k + 1 < chain.vertices.size(); ++k )
        {
            if ( !tr.has_edge( chain.vertices[ k ], chain.vertices[ k + 1 ] ) ) return false;
        }
        return true;
    }

    namespace
    {
        constexpr double usual_step = geometry::lnc_parameter_step;
        // Relative to the segment: with a smaller gap to the next vertex, the usual step is too
        // coarse. The fine one everywhere gives more tetrahedra. From experiments.
        constexpr double narrow_gap = 1e-3;
        // How far the balance may be from the middle. From experiments.
        constexpr double equal_ends = 0.2;

        class segment_recovery
        {
        public:
            segment_recovery( delaunay::triangulation& tr, std::span<const segment> segments,
                              const segment_recovery_options& options )
                : m_tr( tr ), m_store( tr.store() ), m_segments( segments ),
                  m_budget( options.max_steiner_points != 0 ? options.max_steiner_points
                                                            : 32 * segments.size() + 1024 ),
                  m_threads( options.threads ), m_progress( options.progress )
            {
            }

            result<segment_recovery_result> run();

        private:
            result<void> make_chains();
            // The smallest angle between chain c and another one at its end v, at most 90 degrees.
            [[nodiscard]] double smallest_angle( std::uint32_t c, index_t v ) const;
            // Up to this parameter, other segments are closer at end a of chain c, and then at end b.
            [[nodiscard]] double balance( std::uint32_t c ) const;
            // Whether v is an input vertex or on a segment with this end.
            [[nodiscard]] bool is_measured_from( index_t v, index_t end ) const;
            // Where to split the missing subsegment [ k, k + 1 ] of chain c; nothing if it is too
            // short.
            [[nodiscard]] std::optional<double> split_parameter( std::uint32_t c, std::size_t k );
            result<void> split( std::uint32_t c, std::size_t k );
            void enqueue( std::uint32_t c );
            // Enqueues the chains that may have lost an edge to the insertion of v.
            void enqueue_changed( index_t v );
            [[nodiscard]] error budget_exhausted() const;

            delaunay::triangulation& m_tr;
            const geometry::point_store& m_store;
            std::span<const segment> m_segments;
            std::size_t m_budget;
            unsigned m_threads;
            support::progress_scope m_progress;
            segment_recovery_result m_out;
            // Per chain: known to be recovered, and none of its edges can have been lost since.
            std::vector<char> m_recovered;
            std::vector<std::vector<std::uint32_t>> m_vertex_chains; ///< per vertex
            std::vector<index_t> m_last_cavity; ///< per vertex: the last insertion with it at its cavity
            walk_scratch m_walk;
            // Chains to check: new ones, and those that may have lost an edge to an
            // insertion.
            std::deque<std::uint32_t> m_queue;
            std::vector<char> m_queued;
        };

        result<segment_recovery_result> segment_recovery::run()
        {
            if ( auto r = make_chains(); !r ) return r.error();
            m_queued.assign( m_out.chains.size(), 0 );
            for ( std::uint32_t c = 0; c < m_out.chains.size(); ++c ) enqueue( c );
            m_progress.estimate( static_cast<double>( m_queue.size() ) );
            while ( !m_queue.empty() )
            {
                m_progress.advance();
                const std::uint32_t c = m_queue.front();
                m_queue.pop_front();
                m_queued[ c ] = 0;
                ++m_out.statistics.passes;
                if ( m_recovered[ c ] ) continue;
                const auto& vertices = m_out.chains[ c ].vertices;
                std::size_t k = 0;
                while ( k + 1 < vertices.size() && m_tr.has_edge( vertices[ k ], vertices[ k + 1 ] ) ) ++k;
                if ( k + 1 == vertices.size() ) continue;
                if ( auto r = split( c, k ); !r ) return r.error();
            }
            return std::move( m_out );
        }

        result<void> segment_recovery::make_chains()
        {
            const std::size_t n = m_store.input_count();
            m_out.statistics.segments = m_segments.size();
            m_out.chains.reserve( m_segments.size() );
            m_vertex_chains.resize( m_store.size() );
            m_last_cavity.assign( m_store.size(), invalid_index );
            for ( std::size_t i = 0; i < m_segments.size(); ++i )
            {
                const segment& s = m_segments[ i ];
                if ( s.a >= n || s.b >= n || s.a == s.b || m_tr.vertex_of_point()[ s.a ] != s.a ||
                     m_tr.vertex_of_point()[ s.b ] != s.b )
                    return error{ error_code::invalid_input, "segment endpoints must be distinct input vertices" };
                m_out.chains.push_back( { s, { s.a, s.b }, { 0.0, 1.0 } } );
                m_vertex_chains[ s.a ].push_back( static_cast<std::uint32_t>( i ) );
                m_vertex_chains[ s.b ].push_back( static_cast<std::uint32_t>( i ) );
            }
            m_recovered.assign( m_segments.size(), 0 );
            support::parallel_for( m_segments.size(), 1024, m_threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t i = begin; i < end; ++i )
                                           m_recovered[ i ] = m_tr.has_edge( m_segments[ i ].a, m_segments[ i ].b );
                                   } );
            m_out.statistics.initially_missing =
                static_cast<std::size_t>( std::count( m_recovered.begin(), m_recovered.end(), char{ 0 } ) );
            return {};
        }

        double segment_recovery::smallest_angle( std::uint32_t c, index_t v ) const
        {
            const auto direction = [ & ]( std::uint32_t chain )
            {
                const segment& s = m_out.chains[ chain ].seg;
                return sub( m_store.approx( s.a == v ? s.b : s.a ), m_store.approx( v ) );
            };
            const point3d own = direction( c );
            double angle = std::numbers::pi / 2;
            for ( const std::uint32_t other : m_vertex_chains[ v ] )
                if ( other != c ) angle = std::min( angle, angle_between( own, direction( other ) ) );
            return angle;
        }

        double segment_recovery::balance( std::uint32_t c ) const
        {
            // The distance to a segment at a small angle grows in proportion to the angle.
            const segment& s = m_out.chains[ c ].seg;
            const double at_a = smallest_angle( c, s.a ), at_b = smallest_angle( c, s.b );
            return at_a + at_b > 0 ? at_b / ( at_a + at_b ) : 0.5;
        }

        bool segment_recovery::is_measured_from( index_t v, index_t end ) const
        {
            return v < m_store.input_count() || std::ranges::any_of( m_vertex_chains[ v ],
                                                                     [ & ]( std::uint32_t c )
                                                                     {
                                                                         const segment& s = m_out.chains[ c ].seg;
                                                                         return s.a == end || s.b == end;
                                                                     } );
        }

        // Sphere around one end (A if from_a, else B) through R.
        double split_by_sphere( const point3d& A, const point3d& B, double t1, double t2, const point3d& R,
                                bool from_a )
        {
            const double whole = dist( A, B );
            const double rho = dist( from_a ? A : B, R );
            const double tp = from_a ? rho / whole : 1.0 - rho / whole;
            const point3d P = lerp( A, B, tp );
            const double t_near = from_a ? t1 : t2, t_far = from_a ? t2 : t1; // seen from this end
            const double d = dist( R, P );
            if ( d < dist( P, lerp( A, B, t_far ) ) ) return tp;
            if ( d < 0.5 * dist( lerp( A, B, t_near ), P ) ) return from_a ? tp - d / whole : tp + d / whole;
            return 0.5 * ( t_near + tp );
        }

        // The multiple of the largest power of two that is not further than `range` from x.
        double roundest_near( double x, double range )
        {
            if ( !( range > 0 ) ) return x;
            double step = std::ldexp( 1.0, std::ilogb( x + range ) );
            while ( step > 2 * range && std::floor( ( x + range ) / step ) * step < x - range ) step *= 0.5;
            return std::floor( ( x + range ) / step ) * step;
        }

        // Segments with a small angle between them must be split at the same distances from their
        // common end. A split anywhere else is too close to the other segment, which is then split
        // too, and so on along all segments that are nearly parallel.
        std::optional<double> segment_recovery::split_parameter( std::uint32_t c, std::size_t k )
        {
            const segment_chain& ch = m_out.chains[ c ];
            const double t1 = ch.params[ k ], t2 = ch.params[ k + 1 ], middle = 0.5 * ( t1 + t2 );
            const auto rounded = [ & ]( double t, double step ) -> std::optional<double>
            {
                const double r = geometry::quantize_lnc_parameter( t, step );
                return r > t1 && r < t2 ? std::optional( r ) : std::nullopt;
            };
            const double limit = balance( c );
            // A whole segment that both ends are equally close to others. The first split is where
            // the distances from both ends meet.
            const bool is_whole = t1 == 0.0 && t2 == 1.0;
            if ( is_whole && std::abs( limit - middle ) < equal_ends ) return rounded( middle, usual_step );
            const index_t reference = reference_point( m_tr, ch.vertices[ k ], ch.vertices[ k + 1 ], m_walk );
            if ( reference == invalid_index ) return rounded( middle, usual_step );

            const point3d A = m_store.approx( ch.seg.a ), B = m_store.approx( ch.seg.b );
            const point3d R = m_store.approx( reference );
            const bool from_a = middle <= limit;
            double split = split_by_sphere( A, B, t1, t2, R, from_a );
            const double whole = dist( A, B ), gap = dist( lerp( A, B, split ), R );
            if ( !is_measured_from( reference, from_a ? ch.seg.a : ch.seg.b ) )
            {
                // Its distance is that from another end. Round distances keep small differences
                // from adding up along a row of segments.
                const double range = 0.5 * std::min( { gap, ( split - t1 ) * whole, ( t2 - split ) * whole } );
                const double share = roundest_near( ( from_a ? split : 1.0 - split ) * whole, range ) / whole;
                split = from_a ? share : 1.0 - share;
            }
            const double step = gap < narrow_gap * whole ? geometry::fine_lnc_parameter_step : usual_step;
            const auto t = rounded( split, step );
            return t ? t : rounded( middle, step );
        }

        result<void> segment_recovery::split( std::uint32_t c, std::size_t k )
        {
            segment_chain& ch = m_out.chains[ c ];
            auto& st = m_out.statistics;
            const auto name = [ & ]
            {
                return std::to_string( ch.seg.a ) + "-" + std::to_string( ch.seg.b );
            };
            const std::optional<double> t = split_parameter( c, k );
            if ( !t )
                return error{ error_code::numerical_failure,
                              "segment " + name() + " is too short to split",
                              failure_stage::segment_recovery,
                              { ch.seg.a, ch.seg.b } };
            if ( st.steiner_points >= m_budget ) return budget_exhausted();
            auto r = m_tr.insert_steiner( ch.seg.a, ch.seg.b, *t );
            if ( !r ) return r.error();
            const index_t v = r.value();
            if ( m_store.is_explicit( v ) || v != m_store.size() - 1 )
            {
                // Another vertex lies on the segment.
                return error{ error_code::boundary_recovery_failure,
                              "a vertex lies on segment " + name(),
                              failure_stage::segment_recovery,
                              { ch.seg.a, ch.seg.b } };
            }
            const auto at = static_cast<std::ptrdiff_t>( k + 1 );
            ch.vertices.insert( ch.vertices.begin() + at, v );
            ch.params.insert( ch.params.begin() + at, *t );
            m_vertex_chains.emplace_back( 1, c );
            m_last_cavity.push_back( invalid_index );
            ++st.steiner_points;
            st.max_subsegments_per_segment = std::max( st.max_subsegments_per_segment, ch.vertices.size() - 1 );
            enqueue_changed( v );
            enqueue( c );
            return {};
        }

        void segment_recovery::enqueue_changed( index_t v )
        {
            const std::span<const index_t> around = m_tr.last_cavity_vertices();
            for ( const index_t u : around ) m_last_cavity[ u ] = v;
            // Only edges between two of these vertices can be lost.
            const auto lies_between = [ & ]( index_t a, index_t b )
            {
                return m_last_cavity[ a ] == v && m_last_cavity[ b ] == v;
            };
            for ( const index_t u : around )
                for ( const std::uint32_t c : m_vertex_chains[ u ] )
                {
                    const std::vector<index_t>& chain = m_out.chains[ c ].vertices;
                    if ( std::ranges::adjacent_find( chain, lies_between ) == chain.end() ) continue;
                    m_recovered[ c ] = 0;
                    enqueue( c );
                }
        }

        void segment_recovery::enqueue( std::uint32_t c )
        {
            if ( m_queued[ c ] ) return;
            m_queued[ c ] = 1;
            m_queue.push_back( c );
        }

        error segment_recovery::budget_exhausted() const
        {
            std::string list;
            std::vector<index_t> pairs;
            std::size_t missing = 0;
            for ( std::size_t i = 0; i < m_out.chains.size(); ++i )
            {
                const segment_chain& ch = m_out.chains[ i ];
                if ( chain_is_recovered( m_tr, ch ) ) continue;
                if ( pairs.size() < 1000 ) pairs.insert( pairs.end(), { ch.seg.a, ch.seg.b } );
                if ( missing < 10 )
                    list += ( missing ? ", " : "" ) + std::to_string( i ) + " (" + std::to_string( ch.seg.a ) + "-" +
                            std::to_string( ch.seg.b ) + ")";
                ++missing;
            }
            return error{ error_code::boundary_recovery_failure,
                          "Steiner point budget exhausted during segment recovery; " + std::to_string( missing ) +
                              " segment(s) not recovered: " + list + ( missing > 10 ? ", ..." : "" ),
                          failure_stage::segment_recovery, std::move( pairs ) };
        }
    } // namespace

    result<segment_recovery_result> recover_segments( delaunay::triangulation& tr, std::span<const segment> segments,
                                                      const segment_recovery_options& options )
    {
        return segment_recovery( tr, segments, options ).run();
    }
} // namespace tetramesh::constrained
