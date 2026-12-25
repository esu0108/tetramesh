#include <tetramesh/quality.hpp>

#include "tetramesh/quality_internal.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <limits>
#include <numbers>

namespace tetramesh
{
    namespace
    {
        using geometry::cross;
        using geometry::dot;
        using geometry::length;
        using geometry::sub;
        using vec = geometry::point3d;

        constexpr double rad_to_deg = 180.0 / std::numbers::pi;

        // y and x of the angle at each edge, between the half-planes through the other two
        // vertices.
        std::array<std::array<double, 2>, 6> dihedral_directions( const std::array<vec, 4>& p )
        {
            static constexpr std::size_t edges[ 6 ][ 4 ] = { { 0, 1, 2, 3 }, { 0, 2, 1, 3 }, { 0, 3, 1, 2 },
                                                             { 1, 2, 0, 3 }, { 1, 3, 0, 2 }, { 2, 3, 0, 1 } };
            std::array<std::array<double, 2>, 6> out{};
            for ( std::size_t k = 0; k < 6; ++k )
            {
                const auto& e = edges[ k ];
                const vec ev = sub( p[ e[ 1 ] ], p[ e[ 0 ] ] );
                const vec n1 = cross( ev, sub( p[ e[ 2 ] ], p[ e[ 0 ] ] ) );
                const vec n2 = cross( ev, sub( p[ e[ 3 ] ], p[ e[ 0 ] ] ) );
                out[ k ] = { length( cross( n1, n2 ) ), dot( n1, n2 ) };
            }
            return out;
        }

        std::array<double, 6> dihedral_angles( const std::array<vec, 4>& p )
        {
            std::array<double, 6> out{};
            const auto directions = dihedral_directions( p );
            for ( std::size_t k = 0; k < 6; ++k )
                out[ k ] = std::atan2( directions[ k ][ 0 ], directions[ k ][ 1 ] ) * rad_to_deg;
            return out;
        }
    } // namespace

    namespace
    {
        struct basics
        {
            std::array<vec, 4> p;
            vec ab, ac, ad;
            vec ac_x_ad;
            double volume;
            double shortest_edge;
            double longest_edge;
        };
        basics basics_of( const vec& a, const vec& b, const vec& c, const vec& d )
        {
            basics s{ { a, b, c, d }, sub( b, a ), sub( c, a ), sub( d, a ), {}, 0, 0, 0 };
            s.ac_x_ad = cross( s.ac, s.ad );
            s.volume = dot( s.ab, s.ac_x_ad ) / 6.0;
            double shortest2 = std::numeric_limits<double>::infinity(), longest2 = 0;
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j )
                {
                    const vec e = sub( s.p[ j ], s.p[ i ] );
                    const double l2 = dot( e, e );
                    shortest2 = std::min( shortest2, l2 );
                    longest2 = std::max( longest2, l2 );
                }
            s.shortest_edge = std::sqrt( shortest2 );
            s.longest_edge = std::sqrt( longest2 );
            return s;
        }
        // | |b|^2 ( c x d ) + |c|^2 ( d x b ) + |d|^2 ( b x c ) | / | 2 b . ( c x d ) |,
        // relative to a.
        double circumradius_of( const basics& s )
        {
            const vec &cd = s.ac_x_ad, db = cross( s.ad, s.ab ), bc = cross( s.ab, s.ac );
            const double den = 2.0 * dot( s.ab, cd );
            const double lb = dot( s.ab, s.ab ), lc = dot( s.ac, s.ac ), ld = dot( s.ad, s.ad );
            const vec center{ ( lb * cd[ 0 ] + lc * db[ 0 ] + ld * bc[ 0 ] ) / den,
                              ( lb * cd[ 1 ] + lc * db[ 1 ] + ld * bc[ 1 ] ) / den,
                              ( lb * cd[ 2 ] + lc * db[ 2 ] + ld * bc[ 2 ] ) / den };
            return length( center );
        }
    } // namespace

    namespace detail
    {
        size_shape size_shape_of( const vec& a, const vec& b, const vec& c, const vec& d )
        {
            const basics s = basics_of( a, b, c, d );
            if ( !( s.volume > 0 ) ) return { std::numeric_limits<double>::infinity(), s.longest_edge };
            return { circumradius_of( s ) / s.shortest_edge, s.longest_edge };
        }

        double min_dihedral_of( const vec& a, const vec& b, const vec& c, const vec& d )
        {
            smallest_dihedral smallest;
            smallest.include( { a, b, c, d } );
            return smallest.degrees();
        }

        void smallest_dihedral::include( const std::array<vec, 4>& p )
        {
            const double volume =
                dot( sub( p[ 1 ], p[ 0 ] ), geometry::triangle_normal( p[ 0 ], p[ 2 ], p[ 3 ] ) ) / 6.0;
            if ( !( volume > 0 ) )
            {
                m_degrees = 0;
                return;
            }
            for ( const auto& [ y, x ] : dihedral_directions( p ) )
            {
                // Most angles are clearly larger, which needs no arctangent.
                if ( y * m_cos - x * m_sin > 1e-12 * ( y + std::fabs( x ) ) ) continue;
                const double angle = std::atan2( y, x );
                if ( !( angle * rad_to_deg < m_degrees ) ) continue;
                m_degrees = angle * rad_to_deg;
                m_cos = std::cos( angle );
                m_sin = std::sin( angle );
            }
        }
    } // namespace detail

    tetrahedron_quality evaluate_tetrahedron( const vec& a, const vec& b, const vec& c, const vec& d )
    {
        tetrahedron_quality q;
        const basics s = basics_of( a, b, c, d );
        const std::array<vec, 4>& p = s.p;
        q.volume = s.volume;
        q.shortest_edge = s.shortest_edge;
        q.longest_edge = s.longest_edge;

        q.jacobian = 6.0 * q.volume;
        {
            static constexpr std::size_t corner[ 4 ][ 4 ] = {
                { 0, 1, 2, 3 }, { 1, 0, 3, 2 }, { 2, 0, 1, 3 }, { 3, 0, 2, 1 } }; // even permutations
            double sj = std::numeric_limits<double>::infinity();
            for ( const auto& k : corner )
            {
                const vec e1 = sub( p[ k[ 1 ] ], p[ k[ 0 ] ] ), e2 = sub( p[ k[ 2 ] ], p[ k[ 0 ] ] ),
                          e3 = sub( p[ k[ 3 ] ], p[ k[ 0 ] ] );
                const double l = length( e1 ) * length( e2 ) * length( e3 );
                sj = std::min( sj, l > 0 ? dot( e1, cross( e2, e3 ) ) / l : 0.0 );
            }
            q.scaled_jacobian = std::clamp( std::sqrt( 2.0 ) * sj, -1.0, 1.0 );
        }

        if ( !( q.volume > 0 ) )
        { // degenerate or inverted (also NaN)
            q.aspect_ratio = std::numeric_limits<double>::infinity();
            q.min_dihedral_deg = 0;
            q.max_dihedral_deg = 180;
            q.radius_edge_ratio = std::numeric_limits<double>::infinity();
            q.radius_ratio = 0;
            return q;
        }

        const auto angles = dihedral_angles( p );
        q.min_dihedral_deg = *std::min_element( angles.begin(), angles.end() );
        q.max_dihedral_deg = *std::max_element( angles.begin(), angles.end() );

        const double circumradius = circumradius_of( s );

        // Inradius = 3 V / surface area.
        double area = 0;
        static constexpr std::size_t faces[ 4 ][ 3 ] = { { 1, 2, 3 }, { 0, 2, 3 }, { 0, 1, 3 }, { 0, 1, 2 } };
        for ( const auto& f : faces )
            area += 0.5 * length( geometry::triangle_normal( p[ f[ 0 ] ], p[ f[ 1 ] ], p[ f[ 2 ] ] ) );
        const double inradius = 3.0 * q.volume / area;

        q.radius_edge_ratio = circumradius / q.shortest_edge;
        q.radius_ratio = std::clamp( 3.0 * inradius / circumradius, 0.0, 1.0 );
        q.aspect_ratio = q.longest_edge / ( 2.0 * std::sqrt( 6.0 ) * inradius );
        return q;
    }

    std::vector<tetrahedron_quality> evaluate_tetrahedra( const tet_mesh& mesh, unsigned threads )
    {
        const std::size_t nt = mesh.tetrahedra.size() / 4;
        std::vector<tetrahedron_quality> out( nt );
        auto P = [ & ]( index_t v )
        {
            return geometry::point_at( mesh.coordinates, v );
        };
        support::parallel_for( nt, 4096, threads,
                               [ & ]( std::size_t b, std::size_t e )
                               {
                                   for ( std::size_t t = b; t < e; ++t )
                                   {
                                       const index_t* v = &mesh.tetrahedra[ 4 * t ];
                                       out[ t ] =
                                           evaluate_tetrahedron( P( v[ 0 ] ), P( v[ 1 ] ), P( v[ 2 ] ), P( v[ 3 ] ) );
                                   }
                               } );
        return out;
    }

    namespace
    {
        struct accumulator
        {
            metric_summary s{ std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), 0,
                              invalid_index, invalid_index };
            double sum = 0;
            std::size_t n = 0;
            void add( double x, index_t t )
            {
                if ( x < s.min )
                {
                    s.min = x;
                    s.argmin = t;
                }
                if ( x > s.max )
                {
                    s.max = x;
                    s.argmax = t;
                }
                if ( std::isfinite( x ) )
                {
                    sum += x;
                    ++n;
                }
            }
            metric_summary done() const
            {
                metric_summary r = s;
                r.mean = n ? sum / static_cast<double>( n ) : 0.0;
                if ( r.argmin == invalid_index ) r.min = r.max = 0;
                return r;
            }
        };

        // Exact, unless the coordinates are outside the range of the predicates.
        std::int8_t exact_orientation( const tet_mesh& mesh, std::size_t i, double volume )
        {
            geometry::point3d p[ 4 ];
            for ( std::size_t k = 0; k < 4; ++k )
            {
                p[ k ] = geometry::point_at( mesh.coordinates, mesh.tetrahedra[ 4 * i + k ] );
                if ( !geometry::in_guaranteed_range( p[ k ] ) ) return volume > 0 ? 1 : volume < 0 ? -1 : 0;
            }
            return static_cast<std::int8_t>( geometry::orient3d( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] ) );
        }
    } // namespace

    namespace
    {
        void bins_and_orientations( const tet_mesh& mesh, const std::vector<tetrahedron_quality>& q, unsigned threads,
                                    std::vector<std::uint8_t>& bins, std::vector<std::int8_t>& orientation )
        {
            bins.assign( 6 * q.size(), 0 );
            orientation.assign( q.size(), 0 );
            auto P = [ & ]( index_t v )
            {
                return geometry::point_at( mesh.coordinates, v );
            };
            support::parallel_for(
                q.size(), 4096, threads,
                [ & ]( std::size_t b, std::size_t e )
                {
                    for ( std::size_t i = b; i < e; ++i )
                    {
                        orientation[ i ] = exact_orientation( mesh, i, q[ i ].volume );
                        if ( !( q[ i ].volume > 0 ) ) continue;
                        const index_t* v = &mesh.tetrahedra[ 4 * i ];
                        const std::array<vec, 4> p = { P( v[ 0 ] ), P( v[ 1 ] ), P( v[ 2 ] ), P( v[ 3 ] ) };
                        std::size_t k = 6 * i;
                        for ( double a : dihedral_angles( p ) )
                            bins[ k++ ] = static_cast<std::uint8_t>(
                                a > 0 ? std::min<std::size_t>( 17, static_cast<std::size_t>( a / 10.0 ) ) : 0 );
                    }
                } );
        }

        // True if x misses any target.
        bool count_violations( quality_report& r, const quality_targets& targets, const tetrahedron_quality& x )
        {
            bool bad = false;
            if ( targets.max_radius_edge_ratio > 0 && !( x.radius_edge_ratio <= targets.max_radius_edge_ratio ) )
            {
                ++r.radius_edge_violations;
                bad = true;
            }
            if ( targets.min_dihedral_deg > 0 && !( x.min_dihedral_deg >= targets.min_dihedral_deg ) )
            {
                ++r.min_dihedral_violations;
                bad = true;
            }
            if ( targets.max_dihedral_deg < 180 && !( x.max_dihedral_deg <= targets.max_dihedral_deg ) )
            {
                ++r.max_dihedral_violations;
                bad = true;
            }
            if ( targets.min_radius_ratio > 0 && !( x.radius_ratio >= targets.min_radius_ratio ) )
            {
                ++r.radius_ratio_violations;
                bad = true;
            }
            return bad;
        }
    } // namespace

    quality_report analyze( const tet_mesh& mesh, const quality_targets& targets, unsigned threads )
    {
        quality_report r;
        r.targets = targets;
        const auto q = evaluate_tetrahedra( mesh, threads );
        r.tetrahedra = q.size();
        accumulator vol, dmin, dmax, re, rr, ar, jac, sjac;
        std::vector<std::uint8_t> bins;
        std::vector<std::int8_t> orientation;
        bins_and_orientations( mesh, q, threads, bins, orientation );
        for ( std::size_t i = 0; i < q.size(); ++i )
        {
            const auto& x = q[ i ];
            const auto t = static_cast<index_t>( i );
            vol.add( x.volume, t );
            dmin.add( x.min_dihedral_deg, t );
            dmax.add( x.max_dihedral_deg, t );
            re.add( x.radius_edge_ratio, t );
            rr.add( x.radius_ratio, t );
            ar.add( x.aspect_ratio, t );
            jac.add( x.jacobian, t );
            sjac.add( x.scaled_jacobian, t );
            if ( orientation[ i ] < 0 ) ++r.negative_jacobian;
            if ( !( std::fabs( x.scaled_jacobian ) >= 1e-12 ) ) ++r.degenerate;
            if ( x.volume > 0 && x.min_dihedral_deg < targets.sliver_dihedral_deg &&
                 x.radius_edge_ratio <= targets.sliver_radius_edge_ratio )
            {
                ++r.slivers;
            }
            r.total_volume += x.volume;
            if ( orientation[ i ] <= 0 ) ++r.non_positive_volume;
            r.radius_ratio_histogram[ x.radius_ratio > 0 ? std::min<std::size_t>(
                                                               9, static_cast<std::size_t>( x.radius_ratio * 10.0 ) )
                                                         : 0 ]++;

            if ( x.volume > 0 )
            {
                for ( std::size_t k = 0; k < 6; ++k ) r.dihedral_histogram[ bins[ 6 * i + k ] ]++;
            }
            else
            {
                r.dihedral_histogram[ 0 ] += 3; // degenerate: 0 and 180 degrees
                r.dihedral_histogram[ 17 ] += 3;
            }

            if ( count_violations( r, targets, x ) )
            {
                ++r.violating_tetrahedra;
                if ( r.violating.size() < 1000 ) r.violating.push_back( t );
            }
        }
        r.volume = vol.done();
        r.min_dihedral_deg = dmin.done();
        r.max_dihedral_deg = dmax.done();
        r.radius_edge_ratio = re.done();
        r.radius_ratio = rr.done();
        r.aspect_ratio = ar.done();
        r.jacobian = jac.done();
        r.scaled_jacobian = sjac.done();
        r.sliver_fraction =
            r.tetrahedra == 0 ? 0.0 : static_cast<double>( r.slivers ) / static_cast<double>( r.tetrahedra );
        return r;
    }

    quality_comparison compare( const quality_report& before, const quality_report& after )
    {
        quality_comparison c;
        c.tetrahedra = { static_cast<double>( before.tetrahedra ), static_cast<double>( after.tetrahedra ) };
        c.worst_min_dihedral_deg = { before.min_dihedral_deg.min, after.min_dihedral_deg.min };
        c.worst_max_dihedral_deg = { before.max_dihedral_deg.max, after.max_dihedral_deg.max };
        c.worst_radius_edge_ratio = { before.radius_edge_ratio.max, after.radius_edge_ratio.max };
        c.worst_radius_ratio = { before.radius_ratio.min, after.radius_ratio.min };
        c.mean_radius_ratio = { before.radius_ratio.mean, after.radius_ratio.mean };
        c.worst_scaled_jacobian = { before.scaled_jacobian.min, after.scaled_jacobian.min };
        c.slivers = { static_cast<double>( before.slivers ), static_cast<double>( after.slivers ) };
        c.violating_tetrahedra = { static_cast<double>( before.violating_tetrahedra ),
                                   static_cast<double>( after.violating_tetrahedra ) };
        for ( std::size_t i = 0; i < 18; ++i )
        {
            c.dihedral_histogram_change[ i ] = static_cast<std::int64_t>( after.dihedral_histogram[ i ] ) -
                                               static_cast<std::int64_t>( before.dihedral_histogram[ i ] );
        }
        for ( std::size_t i = 0; i < 10; ++i )
        {
            c.radius_ratio_histogram_change[ i ] = static_cast<std::int64_t>( after.radius_ratio_histogram[ i ] ) -
                                                   static_cast<std::int64_t>( before.radius_ratio_histogram[ i ] );
        }
        return c;
    }
} // namespace tetramesh
