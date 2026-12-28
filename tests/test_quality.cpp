#include "meshes.hpp"
#include "tetramesh/geometry/tetrahedron_shape.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numbers>
#include <random>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using vec = std::array<double, 3>;

        const double regular_dihedral = std::acos( 1.0 / 3.0 ) * 180.0 / std::numbers::pi; // 70.5288 degrees

        TEST( Quality, RegularTetrahedron )
        {
            // Edge 2 sqrt( 2 ), volume 8 / 3.
            const auto q = evaluate_tetrahedron( { 1, 1, 1 }, { 1, -1, -1 }, { -1, 1, -1 }, { -1, -1, 1 } );
            const auto r =
                q.volume > 0 ? q : evaluate_tetrahedron( { 1, 1, 1 }, { -1, 1, -1 }, { 1, -1, -1 }, { -1, -1, 1 } );
            EXPECT_NEAR( r.volume, 8.0 / 3.0, 1e-14 );
            EXPECT_NEAR( r.min_dihedral_deg, regular_dihedral, 1e-12 );
            EXPECT_NEAR( r.max_dihedral_deg, regular_dihedral, 1e-12 );
            EXPECT_NEAR( r.radius_edge_ratio, std::sqrt( 6.0 ) / 4.0, 1e-14 );
            EXPECT_NEAR( r.radius_ratio, 1.0, 1e-14 );
            EXPECT_NEAR( r.shortest_edge, 2 * std::sqrt( 2.0 ), 1e-14 );
            EXPECT_NEAR( r.longest_edge, 2 * std::sqrt( 2.0 ), 1e-14 );
            EXPECT_NEAR( r.aspect_ratio, 1.0, 1e-14 );
            EXPECT_NEAR( r.jacobian, 16.0, 1e-13 );
            EXPECT_NEAR( r.scaled_jacobian, 1.0, 1e-14 );
        }

        TEST( Quality, CornerTetrahedron )
        {
            const auto q = evaluate_tetrahedron( { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } );
            EXPECT_NEAR( q.volume, 1.0 / 6.0, 1e-15 );
            EXPECT_NEAR( q.min_dihedral_deg, std::acos( 1.0 / std::sqrt( 3.0 ) ) * 180.0 / std::numbers::pi,
                         1e-12 ); // 54.7356
            EXPECT_NEAR( q.max_dihedral_deg, 90.0, 1e-12 );
            EXPECT_NEAR( q.radius_edge_ratio, std::sqrt( 3.0 ) / 2.0, 1e-14 );
            EXPECT_NEAR( q.radius_ratio, 2.0 / ( 1.0 + std::sqrt( 3.0 ) ), 1e-14 );
            // Corner at the origin with unit edges.
            EXPECT_NEAR( q.jacobian, 1.0, 1e-15 );
            EXPECT_NEAR( q.scaled_jacobian, std::sqrt( 2.0 ) / 2.0, 1e-14 );
            // Inradius 1 / ( 3 + sqrt( 3 ) ).
            EXPECT_NEAR( q.aspect_ratio, std::sqrt( 2.0 ) * ( 3.0 + std::sqrt( 3.0 ) ) / ( 2.0 * std::sqrt( 6.0 ) ),
                         1e-14 );
        }

        // Its radius-edge ratio is good.
        TEST( Quality, SliverIsCaughtByDihedralsAndRadiusRatioOnly )
        {
            const double h = 1e-3;
            const auto q = evaluate_tetrahedron( { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, h }, { 0, -1, h } );
            const auto s =
                q.volume > 0 ? q : evaluate_tetrahedron( { -1, 0, 0 }, { 1, 0, 0 }, { 0, 1, h }, { 0, -1, h } );
            ASSERT_GT( s.volume, 0 );
            EXPECT_LT( s.radius_edge_ratio, 1.0 );
            EXPECT_LT( s.radius_ratio, 0.01 );
            EXPECT_LT( s.min_dihedral_deg, 1.0 );
            EXPECT_GT( s.max_dihedral_deg, 179.0 );
            EXPECT_GT( s.aspect_ratio, 100.0 );
            EXPECT_LT( s.scaled_jacobian, 0.01 );
            EXPECT_GT( s.scaled_jacobian, 0.0 );
        }

        TEST( Quality, DegenerateAndInverted )
        {
            const auto flat = evaluate_tetrahedron( { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 } );
            EXPECT_EQ( flat.volume, 0.0 );
            EXPECT_EQ( flat.radius_ratio, 0.0 );
            EXPECT_EQ( flat.min_dihedral_deg, 0.0 );
            EXPECT_TRUE( std::isinf( flat.radius_edge_ratio ) );
            EXPECT_EQ( flat.jacobian, 0.0 );
            EXPECT_EQ( flat.scaled_jacobian, 0.0 );
            EXPECT_TRUE( std::isinf( flat.aspect_ratio ) );
            const auto inv = evaluate_tetrahedron( { 0, 0, 0 }, { 0, 1, 0 }, { 1, 0, 0 }, { 0, 0, 1 } );
            EXPECT_LT( inv.volume, 0.0 );
            EXPECT_EQ( inv.radius_ratio, 0.0 );
            EXPECT_NEAR( inv.jacobian, -1.0, 1e-15 );
            EXPECT_NEAR( inv.scaled_jacobian, -1.0, 1e-14 ); // clamped
        }

        TEST( Quality, ReportCountsSliversNegativeAndDegenerate )
        {
            const double h = 1e-3;
            tet_mesh m;
            m.coordinates = { 1, 0, 0, -1,   0, 0, 0, 1,    h, 0, -1, h,   // sliver (0..3)
                              0, 0, 0, 1,    0, 0, 0, 1,    0, 0, 0,  1,   // corner (4..7)
                              0, 0, 0, 0.01, 0, 0, 0, 0.01, 0, 0, 0,  50,  // needle (8..11)
                              0, 0, 0, 1,    0, 0, 0, 1,    0, 1, 1,  0 }; // flat (12..15)
            const bool sliver_positive =
                evaluate_tetrahedron( { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, h }, { 0, -1, h } ).volume > 0;
            m.tetrahedra = { sliver_positive ? 0u : 1u,
                             sliver_positive ? 1u : 0u,
                             2,
                             3,
                             4,
                             5,
                             6,
                             7,
                             8,
                             9,
                             10,
                             11,
                             12,
                             13,
                             14,
                             15,
                             4,
                             6,
                             5,
                             7 }; // the corner inverted
            m.input_vertex_count = 16;
            m.tetrahedron_regions.assign( 5, 0 );
            const auto r = analyze( m );
            EXPECT_EQ( r.tetrahedra, 5u );
            EXPECT_EQ( r.slivers, 1u );
            EXPECT_NEAR( r.sliver_fraction, 0.2, 1e-15 );
            EXPECT_EQ( r.negative_jacobian, 1u );
            EXPECT_EQ( r.degenerate, 1u );
            EXPECT_EQ( r.non_positive_volume, 2u );
            EXPECT_NEAR( r.scaled_jacobian.min, -1.0, 1e-14 );
            EXPECT_EQ( r.scaled_jacobian.argmin, 4u );
            EXPECT_NEAR( r.jacobian.max, 1.0, 1e-12 );
            EXPECT_TRUE( std::isinf( r.aspect_ratio.max ) );
        }

        // Compared with other formulas: angles from the face normals, and Crelle's
        // formula for the circumradius.
        TEST( Quality, RandomTetrahedraAgainstIndependentFormulas )
        {
            std::mt19937_64 rng( 3 );
            std::uniform_real_distribution<double> g( -1, 1 );
            auto sub = []( const vec& a, const vec& b )
            {
                return vec{ a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ], a[ 2 ] - b[ 2 ] };
            };
            auto cross = []( const vec& a, const vec& b )
            {
                return vec{ a[ 1 ] * b[ 2 ] - a[ 2 ] * b[ 1 ], a[ 2 ] * b[ 0 ] - a[ 0 ] * b[ 2 ],
                            a[ 0 ] * b[ 1 ] - a[ 1 ] * b[ 0 ] };
            };
            auto dot = []( const vec& a, const vec& b )
            {
                return a[ 0 ] * b[ 0 ] + a[ 1 ] * b[ 1 ] + a[ 2 ] * b[ 2 ];
            };
            auto len = [ & ]( const vec& a )
            {
                return std::sqrt( dot( a, a ) );
            };
            int checked = 0;
            for ( int it = 0; it < 2000; ++it )
            {
                vec p[ 4 ];
                for ( auto& x : p ) x = { g( rng ), g( rng ), g( rng ) };
                double v = dot( sub( p[ 1 ], p[ 0 ] ), cross( sub( p[ 2 ], p[ 0 ] ), sub( p[ 3 ], p[ 0 ] ) ) ) / 6.0;
                if ( v < 0 )
                {
                    std::swap( p[ 0 ], p[ 1 ] );
                    v = -v;
                }
                if ( v < 1e-3 ) continue;
                const auto q = evaluate_tetrahedron( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
                vec n[ 4 ];
                for ( int i = 0; i < 4; ++i )
                {
                    vec f[ 3 ];
                    int k = 0;
                    for ( int j = 0; j < 4; ++j )
                        if ( j != i ) f[ k++ ] = p[ j ];
                    vec nn = cross( sub( f[ 1 ], f[ 0 ] ), sub( f[ 2 ], f[ 0 ] ) );
                    if ( dot( nn, sub( p[ i ], f[ 0 ] ) ) > 0 ) nn = { -nn[ 0 ], -nn[ 1 ], -nn[ 2 ] };
                    const double l = len( nn );
                    n[ i ] = { nn[ 0 ] / l, nn[ 1 ] / l, nn[ 2 ] / l };
                }
                double mn = 180, mx = 0;
                for ( int i = 0; i < 4; ++i )
                    for ( int j = i + 1; j < 4; ++j )
                    {
                        const double a = 180.0 - std::acos( std::clamp( dot( n[ i ], n[ j ] ), -1.0, 1.0 ) ) * 180.0 /
                                                     std::numbers::pi;
                        mn = std::min( mn, a );
                        mx = std::max( mx, a );
                    }
                ASSERT_NEAR( q.min_dihedral_deg, mn, 1e-7 );
                ASSERT_NEAR( q.max_dihedral_deg, mx, 1e-7 );
                const double a = len( sub( p[ 0 ], p[ 1 ] ) ), A = len( sub( p[ 2 ], p[ 3 ] ) );
                const double b = len( sub( p[ 0 ], p[ 2 ] ) ), B = len( sub( p[ 1 ], p[ 3 ] ) );
                const double c = len( sub( p[ 0 ], p[ 3 ] ) ), C = len( sub( p[ 1 ], p[ 2 ] ) );
                const double x = a * A, y = b * B, z = c * C;
                const double R =
                    std::sqrt( ( x + y + z ) * ( x + y - z ) * ( x - y + z ) * ( -x + y + z ) ) / ( 24.0 * v );
                ASSERT_NEAR( q.radius_edge_ratio * q.shortest_edge, R, 1e-9 * R );
                ASSERT_NEAR( q.volume, v, 1e-14 );
                ++checked;
            }
            EXPECT_GT( checked, 500 );
        }

        TEST( Quality, AnalyzeReportAndTargets )
        {
            const auto m = test::star_prism_mesh( 40, 2.0, 1.6, 1.0 );
            auto gen = generate( m.view() );
            ASSERT_TRUE( gen );
            const tet_mesh& mesh = gen.value().mesh;
            quality_targets tg;
            tg.max_radius_edge_ratio = 2.0;
            tg.min_dihedral_deg = 10.0;
            tg.max_dihedral_deg = 165.0;
            tg.min_radius_ratio = 0.1;
            const auto r = analyze( mesh, tg );
            const auto q = evaluate_tetrahedra( mesh );
            ASSERT_EQ( r.tetrahedra, q.size() );
            std::size_t sum_d = 0, sum_r = 0;
            for ( auto x : r.dihedral_histogram ) sum_d += x;
            for ( auto x : r.radius_ratio_histogram ) sum_r += x;
            EXPECT_EQ( sum_d, 6 * q.size() );
            EXPECT_EQ( sum_r, q.size() );
            std::size_t re = 0, dmin = 0, dmax = 0, rr = 0, any = 0;
            double total = 0, worst = 180;
            for ( const auto& x : q )
            {
                const bool a = !( x.radius_edge_ratio <= 2.0 ), b = !( x.min_dihedral_deg >= 10.0 ),
                           c = !( x.max_dihedral_deg <= 165.0 ), d = !( x.radius_ratio >= 0.1 );
                re += a;
                dmin += b;
                dmax += c;
                rr += d;
                any += ( a || b || c || d );
                total += x.volume;
                worst = std::min( worst, x.min_dihedral_deg );
            }
            EXPECT_EQ( r.radius_edge_violations, re );
            EXPECT_EQ( r.min_dihedral_violations, dmin );
            EXPECT_EQ( r.max_dihedral_violations, dmax );
            EXPECT_EQ( r.radius_ratio_violations, rr );
            EXPECT_EQ( r.violating_tetrahedra, any );
            EXPECT_GT( any, 0u );
            EXPECT_EQ( r.violating.size(), std::min<std::size_t>( any, 1000 ) );
            EXPECT_TRUE( std::is_sorted( r.violating.begin(), r.violating.end() ) );
            EXPECT_DOUBLE_EQ( r.min_dihedral_deg.min, worst );
            EXPECT_EQ( q[ r.min_dihedral_deg.argmin ].min_dihedral_deg, worst );
            EXPECT_NEAR( r.total_volume, total, 1e-12 * std::fabs( total ) );
            EXPECT_EQ( r.non_positive_volume, 0u );
        }

        // Angles 90 and 54.74 degrees, radius ratio 0.732.
        TEST( Quality, HistogramBins )
        {
            test::mesh m;
            m.coords = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
            m.tris = { 0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3 };
            auto gen = generate( m.view() );
            ASSERT_TRUE( gen ) << gen.error().message;
            ASSERT_EQ( gen.value().mesh.tetrahedra.size(), 4u );
            const auto r = analyze( gen.value().mesh );
            for ( std::size_t i = 0; i < 18; ++i )
            {
                const std::size_t expected = i == 5 ? 3u : ( i == 9 ? 3u : 0u );
                EXPECT_EQ( r.dihedral_histogram[ i ], expected ) << "bin " << i;
            }
            for ( std::size_t i = 0; i < 10; ++i )
                EXPECT_EQ( r.radius_ratio_histogram[ i ], i == 7 ? 1u : 0u ) << "bin " << i;
        }

        TEST( Quality, CompareReports )
        {
            auto a = generate( test::box_mesh().view() );
            auto b = generate( test::uv_sphere_mesh( 8, 16 ).view() );
            ASSERT_TRUE( a && b );
            const auto ra = analyze( a.value().mesh ), rb = analyze( b.value().mesh );
            const auto c = compare( ra, rb );
            EXPECT_EQ( c.tetrahedra.difference(),
                       static_cast<double>( rb.tetrahedra ) - static_cast<double>( ra.tetrahedra ) );
            EXPECT_EQ( c.worst_min_dihedral_deg.before, ra.min_dihedral_deg.min );
            EXPECT_EQ( c.worst_min_dihedral_deg.after, rb.min_dihedral_deg.min );
            EXPECT_EQ( c.worst_radius_edge_ratio.after, rb.radius_edge_ratio.max );
            for ( std::size_t i = 0; i < 18; ++i )
            {
                EXPECT_EQ( c.dihedral_histogram_change[ i ],
                           static_cast<std::int64_t>( rb.dihedral_histogram[ i ] ) -
                               static_cast<std::int64_t>( ra.dihedral_histogram[ i ] ) );
            }
            const auto same = compare( ra, ra );
            EXPECT_EQ( same.mean_radius_ratio.difference(), 0.0 );
        }

        TEST( BoundaryIds, PassedThroughFromSurfaceIds )
        {
            test::mesh m = test::hollow_box_mesh();
            std::vector<std::int32_t> ids( m.tris.size() / 3 );
            for ( std::size_t i = 0; i < ids.size(); ++i )
                ids[ i ] = static_cast<std::int32_t>( 100 + i / 2 ); // one id per side
            surface_mesh_view view{ m.coords, m.tris, ids };
            auto r = generate( view );
            ASSERT_TRUE( r ) << r.error().message;
            const auto& out = r.value().mesh;
            ASSERT_EQ( out.boundary_triangle_surface_ids.size(), out.boundary_triangle_sources.size() );
            for ( std::size_t b = 0; b < out.boundary_triangle_sources.size(); ++b )
            {
                EXPECT_EQ( out.boundary_triangle_surface_ids[ b ], ids[ out.boundary_triangle_sources[ b ] ] );
            }
            EXPECT_TRUE( validate_mesh( out, view ).is_valid() );
            // A wrong id.
            tet_mesh bad = out;
            bad.boundary_triangle_surface_ids[ 0 ] += 1;
            EXPECT_FALSE( validate_mesh( bad, view ).is_valid() );
            auto plain = generate( m.view() );
            ASSERT_TRUE( plain );
            for ( auto id : plain.value().mesh.boundary_triangle_surface_ids ) EXPECT_EQ( id, 0 );
            // A wrong number of ids.
            ids.pop_back();
            surface_mesh_view short_view{ m.coords, m.tris, ids };
            auto e = generate( short_view );
            ASSERT_FALSE( e );
            EXPECT_EQ( e.error().code, error_code::invalid_input );
        }

        // Identical, not just close.
        TEST( Quality, DetailFunctionsAreIdenticalToEvaluateTetrahedron )
        {
            std::mt19937_64 rng( 5 );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            int degenerate = 0;
            for ( int it = 0; it < 20000; ++it )
            {
                std::array<std::array<double, 3>, 4> p;
                for ( auto& x : p ) x = { u( rng ), u( rng ), u( rng ) };
                if ( it % 10 == 0 ) p[ 3 ] = p[ 0 ]; // degenerate
                if ( it % 10 == 1 ) std::swap( p[ 0 ], p[ 1 ] );
                const auto q = evaluate_tetrahedron( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
                const auto s = geometry::size_shape_of( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
                const double m = geometry::min_dihedral_of( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
                EXPECT_EQ( std::memcmp( &s.radius_edge_ratio, &q.radius_edge_ratio, sizeof( double ) ), 0 ) << it;
                EXPECT_EQ( std::memcmp( &s.longest_edge, &q.longest_edge, sizeof( double ) ), 0 ) << it;
                EXPECT_EQ( std::memcmp( &m, &q.min_dihedral_deg, sizeof( double ) ), 0 ) << it;
                degenerate += !( q.volume > 0 );
            }
            EXPECT_GT( degenerate, 5000 );
        }
    } // namespace
} // namespace tetramesh
