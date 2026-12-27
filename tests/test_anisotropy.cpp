#include "meshes.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/metric.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using point = std::array<double, 3>;

        point vertex( const tet_mesh& m, index_t v )
        {
            return { m.coordinates[ 3 * v ], m.coordinates[ 3 * v + 1 ], m.coordinates[ 3 * v + 2 ] };
        }

        double total_volume( const tet_mesh& m )
        {
            double s = 0;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
            {
                const point a = vertex( m, m.tetrahedra[ 4 * t ] ), b = vertex( m, m.tetrahedra[ 4 * t + 1 ] ),
                            c = vertex( m, m.tetrahedra[ 4 * t + 2 ] ), d = vertex( m, m.tetrahedra[ 4 * t + 3 ] );
                const double u[ 3 ] = { b[ 0 ] - a[ 0 ], b[ 1 ] - a[ 1 ], b[ 2 ] - a[ 2 ] };
                const double v[ 3 ] = { c[ 0 ] - a[ 0 ], c[ 1 ] - a[ 1 ], c[ 2 ] - a[ 2 ] };
                const double w[ 3 ] = { d[ 0 ] - a[ 0 ], d[ 1 ] - a[ 1 ], d[ 2 ] - a[ 2 ] };
                s += ( u[ 0 ] * ( v[ 1 ] * w[ 2 ] - v[ 2 ] * w[ 1 ] ) - u[ 1 ] * ( v[ 0 ] * w[ 2 ] - v[ 2 ] * w[ 0 ] ) +
                       u[ 2 ] * ( v[ 0 ] * w[ 1 ] - v[ 1 ] * w[ 0 ] ) ) /
                     6.0;
            }
            return s;
        }

        generate_options fine( double h )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.optimization.enabled = true;
            o.merge_coplanar_facets = true;
            o.threads = 2;
            return o;
        }

        const std::array<point, 3> axes{ { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } } };

        metric_field constant( double hx, double hy, double hz )
        {
            const metric_tensor m = metric_from_directions( axes, { hx, hy, hz } ).value();
            metric_field f;
            f.function = [ m ]( const point& )
            {
                return m;
            };
            return f;
        }

        // Thin near z = 0.
        metric_field layer()
        {
            metric_field f;
            f.function = []( const point& p )
            {
                const double hz = std::min( 0.02 + 0.3 * std::fabs( p[ 2 ] ), 0.2 );
                return metric_from_directions( axes, { 0.2, 0.2, hz } ).value();
            };
            return f;
        }

        anisotropic_options options( const metric_field& f )
        {
            anisotropic_options o;
            o.metric = f;
            o.threads = 2;
            return o;
        }

        TEST( Metric, Construction )
        {
            const metric_tensor m = metric_from_directions( axes, { 0.5, 0.25, 2.0 } ).value();
            EXPECT_NEAR( m[ 0 ], 4.0, 1e-12 );
            EXPECT_NEAR( m[ 1 ], 16.0, 1e-12 );
            EXPECT_NEAR( m[ 2 ], 0.25, 1e-12 );
            for ( std::size_t k = 3; k < 6; ++k ) EXPECT_NEAR( m[ k ], 0.0, 1e-12 );
            // Rotated by 45 degrees.
            const double c = std::sqrt( 0.5 );
            const auto r = metric_from_directions( { { { c, c, 0 }, { -1, 1, 0 }, { 0, 0, 3 } } }, { 1.0, 0.5, 1.0 } );
            ASSERT_TRUE( r );
            EXPECT_NEAR( metric_length( r.value(), { 0, 0, 0 }, { 2 * c, 2 * c, 0 } ), 2.0, 1e-12 );
            EXPECT_NEAR( metric_length( r.value(), { 1, 1, 1 }, { 1 - c, 1 + c, 1 } ), 2.0, 1e-12 );
            EXPECT_NEAR( metric_length( r.value(), { 0, 0, 0 }, { 0, 0, 1 } ), 1.0, 1e-12 );
            // Not orthogonal.
            const auto g = metric_from_directions( { { { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 } } }, { 1.0, 0.5, 0.25 } );
            ASSERT_TRUE( g );
            EXPECT_NEAR( g.value()[ 0 ], 1.0, 1e-12 );
            EXPECT_NEAR( g.value()[ 1 ], 4.0, 1e-12 );
            EXPECT_NEAR( g.value()[ 2 ], 16.0, 1e-12 );
            EXPECT_FALSE( metric_from_directions( axes, { 1.0, 0.0, 1.0 } ) );
            EXPECT_FALSE( metric_from_directions( axes, { 1.0, -1.0, 1.0 } ) );
            EXPECT_FALSE( metric_from_directions( axes, { 1.0, std::nan( "" ), 1.0 } ) );
            EXPECT_FALSE( metric_from_directions( { { { 1, 0, 0 }, { 2, 0, 0 }, { 0, 0, 1 } } }, { 1.0, 1.0, 1.0 } ) );
            EXPECT_TRUE( is_metric( isotropic_metric( 0.1 ) ) );
            EXPECT_NEAR( isotropic_metric( 0.1 )[ 0 ], 100.0, 1e-9 );
            EXPECT_FALSE( is_metric( { 1, 1, 1, 1, 0, 0 } ) );  // singular
            EXPECT_FALSE( is_metric( { 1, 1, -1, 0, 0, 0 } ) ); // indefinite
            EXPECT_FALSE( is_metric( { 1, 1, 1, 0, 0, std::nan( "" ) } ) );
            EXPECT_TRUE( is_metric( { 2, 2, 2, 1, 1, 1 } ) );
            EXPECT_FALSE( is_metric( { 1, 1, 1, -0.6, -0.6, -0.6 } ) ); // an eigenvalue 1 - 2 * 0.6
        }

        TEST( Metric, AnalyzeARegularTetrahedron )
        {
            // A regular tetrahedron with edge 1.
            tet_mesh m;
            m.coordinates = {
                0, 0, 0, 1, 0, 0, 0.5, std::sqrt( 3.0 ) / 2, 0, 0.5, std::sqrt( 3.0 ) / 6, std::sqrt( 2.0 / 3.0 ) };
            m.tetrahedra = { 0, 1, 2, 3 };
            m.tetrahedron_regions = { 0 };
            metric_field f;
            f.function = []( const point& )
            {
                return isotropic_metric( 1.0 );
            };
            const metric_report r = analyze_metric( m, f );
            EXPECT_EQ( r.edges, 6u );
            EXPECT_EQ( r.short_edges + r.long_edges, 0u );
            EXPECT_NEAR( r.mean_length, 1.0, 1e-12 );
            EXPECT_NEAR( r.efficiency, 1.0, 1e-12 );
            EXPECT_NEAR( r.min_dihedral_deg, 70.528779, 1e-5 );
            EXPECT_NEAR( r.max_radius_edge_ratio, std::sqrt( 6.0 ) / 4, 1e-12 );
            f.function = []( const point& )
            {
                return isotropic_metric( 0.5 );
            };
            const metric_report h = analyze_metric( m, f );
            EXPECT_EQ( h.long_edges, 6u );
            EXPECT_NEAR( h.min_length, 2.0, 1e-12 );
            EXPECT_NEAR( h.efficiency, std::exp( -0.5 ), 1e-12 );
            EXPECT_NEAR( h.min_dihedral_deg, 70.528779, 1e-5 ); // the same shape
            // Flat in the metric.
            f = constant( 1.0, 1.0, 20.0 );
            EXPECT_NEAR( analyze_metric( m, f ).min_dihedral_deg,
                         std::atan( std::sqrt( 2.0 / 3.0 ) / 20.0 / ( std::sqrt( 3.0 ) / 6.0 ) ) * 180.0 /
                             std::acos( -1.0 ),
                         1e-9 );
            f.function = []( const point& )
            {
                return metric_tensor{ 1, 1, -1, 0, 0, 0 };
            };
            const metric_report bad = analyze_metric( m, f );
            EXPECT_EQ( bad.edges, 0u );
            EXPECT_EQ( bad.invalid_metrics, 7u ); // 6 midpoints and 1 centroid
        }

        TEST( Anisotropy, ConstantMetricOnABox )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), fine( 0.2 ) );
            ASSERT_TRUE( g ) << g.error().message;
            const metric_field f = constant( 0.2, 0.2, 0.04 );
            const metric_report before = analyze_metric( g.value().mesh, f );
            const auto r = adapt_anisotropic( g.value().mesh, m.view(), options( f ) );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& out = r.value().mesh;
            EXPECT_TRUE( validate_mesh( out, m.view() ).is_valid() );
            const metric_report after = analyze_metric( out, f );
            EXPECT_EQ( after.long_edges, 0u );
            EXPECT_GT( after.efficiency, 0.8 );
            EXPECT_GT( after.efficiency, before.efficiency + 0.15 );
            EXPECT_EQ( after.below_10_deg, 0u );
            EXPECT_LT( after.short_edges * 5, after.edges );
            EXPECT_NEAR( total_volume( out ), 1.0, 1e-12 );
            const auto& s = r.value().statistics;
            EXPECT_GT( s.anisotropy.split_interior, 0u );
            EXPECT_GT( s.anisotropy.split_facet, 0u );
            EXPECT_GT( s.anisotropy.split_segment, 0u );
            EXPECT_GT( s.coarsening.removed_interior, 0u );
            EXPECT_FALSE( s.anisotropy.point_limit );
            ASSERT_EQ( out.input_vertex_count, m.vertex_count() );
            for ( std::size_t i = 0; i < m.coords.size(); ++i ) EXPECT_EQ( out.coordinates[ i ], m.coords[ i ] );
            ASSERT_EQ( r.value().parent_tetrahedra.size(), out.tetrahedra.size() / 4 );
            for ( const index_t p : r.value().parent_tetrahedra ) EXPECT_LT( p, g.value().mesh.tetrahedra.size() / 4 );
        }

        TEST( Anisotropy, BoundaryLayerOnAHollowBox )
        {
            // A boundary layer at z = 0.
            const auto m = test::hollow_box_mesh();
            const auto g = generate( m.view(), fine( 0.4 ) );
            ASSERT_TRUE( g ) << g.error().message;
            const metric_field f = layer();
            const auto r = adapt_anisotropic( g.value().mesh, m.view(), options( f ) );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& out = r.value().mesh;
            EXPECT_TRUE( validate_mesh( out, m.view() ).is_valid() );
            const metric_report after = analyze_metric( out, f );
            EXPECT_GT( after.efficiency, 0.8 );
            EXPECT_LT( after.long_edges * 1000, after.edges );
            EXPECT_LT( after.below_10_deg * 5000, out.tetrahedra.size() / 4 );
            EXPECT_NEAR( total_volume( out ), 26.0, 1e-9 );
            std::size_t near = 0, thin = 0;
            for ( std::size_t t = 0; t < out.tetrahedra.size() / 4; ++t )
            {
                point lo{ 1e9, 1e9, 1e9 }, hi{ -1e9, -1e9, -1e9 };
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const point p = vertex( out, out.tetrahedra[ 4 * t + i ] );
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        lo[ k ] = std::min( lo[ k ], p[ k ] );
                        hi[ k ] = std::max( hi[ k ], p[ k ] );
                    }
                }
                if ( std::fabs( 0.5 * ( lo[ 2 ] + hi[ 2 ] ) ) > 0.02 ) continue;
                ++near;
                if ( hi[ 2 ] - lo[ 2 ] < 0.25 * ( hi[ 0 ] - lo[ 0 ] ) ) ++thin;
            }
            EXPECT_GT( near, 100u );
            EXPECT_GT( 10 * thin, 8 * near );
        }

        TEST( Anisotropy, ElementMetricsAndThreads )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), fine( 0.25 ) );
            ASSERT_TRUE( g ) << g.error().message;
            const metric_field f = constant( 0.3, 0.1, 0.2 );
            anisotropic_options o = options( f );
            o.threads = 1;
            const auto a = adapt_anisotropic( g.value().mesh, m.view(), o );
            ASSERT_TRUE( a ) << a.error().message;
            o.threads = 3;
            const auto b = adapt_anisotropic( g.value().mesh, m.view(), o );
            ASSERT_TRUE( b ) << b.error().message;
            EXPECT_EQ( a.value().mesh.coordinates, b.value().mesh.coordinates );
            EXPECT_EQ( a.value().mesh.tetrahedra, b.value().mesh.tetrahedra );
            const std::vector<metric_tensor> per( g.value().mesh.tetrahedra.size() / 4, f.function( { 0, 0, 0 } ) );
            anisotropic_options e;
            e.element_metrics = per;
            e.threads = 2;
            const auto c = adapt_anisotropic( g.value().mesh, m.view(), e );
            ASSERT_TRUE( c ) << c.error().message;
            EXPECT_EQ( a.value().mesh.coordinates, c.value().mesh.coordinates );
            EXPECT_EQ( a.value().mesh.tetrahedra, c.value().mesh.tetrahedra );
            // About as good as with the function.
            const metric_field l = layer();
            std::vector<metric_tensor> sampled( g.value().mesh.tetrahedra.size() / 4 );
            for ( std::size_t t = 0; t < sampled.size(); ++t )
            {
                point ct{ 0, 0, 0 };
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const point p = vertex( g.value().mesh, g.value().mesh.tetrahedra[ 4 * t + i ] );
                    for ( std::size_t k = 0; k < 3; ++k ) ct[ k ] += 0.25 * p[ k ];
                }
                sampled[ t ] = l.function( ct );
            }
            e.element_metrics = sampled;
            const auto d = adapt_anisotropic( g.value().mesh, m.view(), e );
            ASSERT_TRUE( d ) << d.error().message;
            EXPECT_TRUE( validate_mesh( d.value().mesh, m.view() ).is_valid() );
            const auto by_function = adapt_anisotropic( g.value().mesh, m.view(), options( l ) );
            ASSERT_TRUE( by_function ) << by_function.error().message;
            const double fit = analyze_metric( d.value().mesh, l ).efficiency;
            EXPECT_GT( fit, 0.75 );
            EXPECT_GT( fit, analyze_metric( by_function.value().mesh, l ).efficiency - 0.05 );
        }

        TEST( Anisotropy, SegmentsAndMergedFacetsStay )
        {
            // Segments along the axis and across it.
            auto m = test::cylinder_mesh( 24, 0.5, 1.0 );
            const index_t a = m.add_vertex( 0, 0, 0.2 ), b = m.add_vertex( 0, 0, 0.8 ),
                          c = m.add_vertex( -0.3, 0, 0.5 ), d = m.add_vertex( 0.3, 0.1, 0.5 );
            m.add_segment( a, b );
            m.add_segment( c, d );
            const auto g = generate( m.view(), fine( 0.15 ) );
            ASSERT_TRUE( g ) << g.error().message;
            const auto r = adapt_anisotropic( g.value().mesh, m.view(), options( constant( 0.05, 0.2, 0.2 ) ) );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& out = r.value().mesh;
            const auto report = validate_mesh( out, m.view() );
            EXPECT_TRUE( report.is_valid() );
            EXPECT_EQ( report.uncovered_segments, 0u );
            std::array<std::size_t, 2> edges{ 0, 0 };
            for ( const index_t s : out.segment_edge_sources ) ++edges[ s ];
            EXPECT_GT( edges[ 0 ], 2u );
            EXPECT_GT( edges[ 1 ], 6u ); // across the small size
            EXPECT_EQ( analyze_metric( out, constant( 0.05, 0.2, 0.2 ) ).long_edges, 0u );
        }

        TEST( Anisotropy, PointLimit )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), fine( 0.3 ) );
            ASSERT_TRUE( g ) << g.error().message;
            anisotropic_options o = options( constant( 0.01, 0.01, 0.01 ) );
            o.max_points = g.value().mesh.coordinates.size() / 3 + 500;
            const auto r = adapt_anisotropic( g.value().mesh, m.view(), o );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_TRUE( r.value().statistics.anisotropy.point_limit );
            EXPECT_LE( r.value().mesh.coordinates.size() / 3, o.max_points );
            EXPECT_TRUE( validate_mesh( r.value().mesh, m.view() ).is_valid() );
        }

        TEST( Anisotropy, Errors )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), fine( 0.4 ) );
            ASSERT_TRUE( g ) << g.error().message;
            auto fails = [ & ]( const anisotropic_options& o )
            {
                const auto r = adapt_anisotropic( g.value().mesh, m.view(), o );
                return !r && r.error().code == error_code::invalid_input;
            };
            const metric_field f = constant( 0.2, 0.2, 0.2 );
            EXPECT_TRUE( fails( anisotropic_options{} ) ); // no metric
            anisotropic_options both = options( f );
            const std::vector<metric_tensor> per( g.value().mesh.tetrahedra.size() / 4, isotropic_metric( 0.2 ) );
            both.element_metrics = per;
            EXPECT_TRUE( fails( both ) );
            anisotropic_options wrong;
            const std::vector<metric_tensor> few( 3, isotropic_metric( 0.2 ) );
            wrong.element_metrics = few;
            EXPECT_TRUE( fails( wrong ) );
            std::vector<metric_tensor> bad = per;
            bad[ 1 ] = { 1, 1, -1, 0, 0, 0 };
            anisotropic_options not_spd;
            not_spd.element_metrics = bad;
            EXPECT_TRUE( fails( not_spd ) );
            anisotropic_options lengths = options( f );
            lengths.min_length = 1.5;
            EXPECT_TRUE( fails( lengths ) );
            metric_field indefinite;
            indefinite.function = []( const point& p )
            {
                return p[ 2 ] > 0.5 ? metric_tensor{ 1, 1, -1, 0, 0, 0 } : isotropic_metric( 0.2 );
            };
            EXPECT_TRUE( fails( options( indefinite ) ) );
            // A mesh of another input.
            const auto other = test::box_mesh( 0, 0, 0, 2, 1, 1 );
            const auto r = adapt_anisotropic( g.value().mesh, other.view(), options( f ) );
            EXPECT_FALSE( r );
        }
    } // namespace
} // namespace tetramesh
