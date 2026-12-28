#include <tetramesh/quality.hpp>

#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/tetrahedron_shape.hpp"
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

        std::array<double, 6> dihedral_angles( const std::array<vec, 4>& p )
        {
            std::array<double, 6> out{};
            const auto directions = geometry::dihedral_directions( p );
            for ( std::size_t k = 0; k < 6; ++k )
                out[ k ] = std::atan2( directions[ k ][ 0 ], directions[ k ][ 1 ] ) * rad_to_deg;
            return out;
        }
    } // namespace

    tetrahedron_quality evaluate_tetrahedron( const vec& a, const vec& b, const vec& c, const vec& d )
    {
        tetrahedron_quality q;
        const std::array<vec, 4> p{ a, b, c, d };
        const geometry::tetrahedron_edges edges = geometry::edges_of( a, b, c, d );
        q.volume = edges.volume;
        q.shortest_edge = edges.shortest;
        q.longest_edge = edges.longest;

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

        const double circumradius = geometry::circumradius_of( edges );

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
