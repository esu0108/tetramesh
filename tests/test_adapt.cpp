#include "meshes.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <string>

namespace tetramesh
{
    namespace
    {
        using point = std::array<double, 3>;

        point vertex( const tet_mesh& m, index_t v )
        {
            return { m.coordinates[ 3 * v ], m.coordinates[ 3 * v + 1 ], m.coordinates[ 3 * v + 2 ] };
        }

        point centroid( const tet_mesh& m, std::size_t t )
        {
            point c{ 0, 0, 0 };
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const point p = vertex( m, m.tetrahedra[ 4 * t + i ] );
                for ( std::size_t k = 0; k < 3; ++k ) c[ k ] += 0.25 * p[ k ];
            }
            return c;
        }

        double volume( const point& a, const point& b, const point& c, const point& d )
        {
            const double u[ 3 ] = { b[ 0 ] - a[ 0 ], b[ 1 ] - a[ 1 ], b[ 2 ] - a[ 2 ] };
            const double v[ 3 ] = { c[ 0 ] - a[ 0 ], c[ 1 ] - a[ 1 ], c[ 2 ] - a[ 2 ] };
            const double w[ 3 ] = { d[ 0 ] - a[ 0 ], d[ 1 ] - a[ 1 ], d[ 2 ] - a[ 2 ] };
            return ( u[ 0 ] * ( v[ 1 ] * w[ 2 ] - v[ 2 ] * w[ 1 ] ) - u[ 1 ] * ( v[ 0 ] * w[ 2 ] - v[ 2 ] * w[ 0 ] ) +
                     u[ 2 ] * ( v[ 0 ] * w[ 1 ] - v[ 1 ] * w[ 0 ] ) ) /
                   6.0;
        }

        double tet_volume( const tet_mesh& m, std::size_t t )
        {
            return volume( vertex( m, m.tetrahedra[ 4 * t ] ), vertex( m, m.tetrahedra[ 4 * t + 1 ] ),
                           vertex( m, m.tetrahedra[ 4 * t + 2 ] ), vertex( m, m.tetrahedra[ 4 * t + 3 ] ) );
        }

        double total_volume( const tet_mesh& m )
        {
            double s = 0;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t ) s += tet_volume( m, t );
            return s;
        }

        double longest_edge( const tet_mesh& m, std::size_t t )
        {
            double best = 0;
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j )
                {
                    const point a = vertex( m, m.tetrahedra[ 4 * t + i ] ), b = vertex( m, m.tetrahedra[ 4 * t + j ] );
                    best = std::max( best, std::hypot( a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ], a[ 2 ] - b[ 2 ] ) );
                }
            return best;
        }

        generate_options coarse( double h, bool merge = true )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.merge_coplanar_facets = merge;
            o.threads = 2;
            return o;
        }

        // `fine` where the centroid has x < cut.
        std::vector<double> sizes_left_of( const tet_mesh& m, double cut, double fine )
        {
            std::vector<double> s( m.tetrahedra.size() / 4, 0.0 );
            for ( std::size_t t = 0; t < s.size(); ++t )
                if ( centroid( m, t )[ 0 ] < cut ) s[ t ] = fine;
            return s;
        }

        std::set<std::array<index_t, 4>> tetrahedra_of( const tet_mesh& m )
        {
            std::set<std::array<index_t, 4>> out;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
                out.insert( { m.tetrahedra[ 4 * t ], m.tetrahedra[ 4 * t + 1 ], m.tetrahedra[ 4 * t + 2 ],
                              m.tetrahedra[ 4 * t + 3 ] } );
            return out;
        }

        TEST( Adapt, TriangulationOfADomain )
        {
            const std::vector<geometry::point3d> pts{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 1, 1 } };
            const std::vector<std::array<index_t, 4>> tets{ { 0, 1, 2, 3 }, { 1, 2, 3, 4 } };
            std::vector<std::array<index_t, 4>> oriented;
            const geometry::point_store probe( pts );
            for ( auto t : tets )
            {
                if ( geometry::orient3d( probe, t[ 0 ], t[ 1 ], t[ 2 ], t[ 3 ] ) == geometry::sign::negative )
                    std::swap( t[ 0 ], t[ 1 ] );
                oriented.push_back( t );
            }
            auto tr = delaunay::triangulation::from_tetrahedra( geometry::point_store( pts ), oriented );
            ASSERT_TRUE( tr );
            const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::domain );
            EXPECT_TRUE( chk.ok ) << chk.message;
            EXPECT_EQ( chk.finite_tetrahedra, 2u );
            EXPECT_EQ( chk.ghost_tetrahedra, 6u );
            // A wrong orientation, or three tetrahedra at a face.
            auto bad = oriented;
            std::swap( bad[ 0 ][ 0 ], bad[ 0 ][ 1 ] );
            EXPECT_FALSE( delaunay::triangulation::from_tetrahedra( geometry::point_store( pts ), bad ) );
        }

        TEST( Adapt, RefinesWhereTheElementSizesAsk )
        {
            // Only the part left of x = 1.5 is refined; the far part must stay the same.
            const auto m = test::hollow_box_mesh();
            const auto g = generate( m.view(), coarse( 0.4 ) );
            ASSERT_TRUE( g );
            const tet_mesh& before = g.value().mesh;
            const auto sizes = sizes_left_of( before, 1.5, 0.15 );
            adapt_options a;
            a.refinement.size.global_size = 0.4;
            a.element_sizes = sizes;
            a.threads = 2;
            const auto r = refine_mesh( before, m.view(), a );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& after = r.value().mesh;
            EXPECT_TRUE( validate_mesh( after, m.view() ).is_valid() );
            const std::size_t nt = after.tetrahedra.size() / 4;
            EXPECT_GT( nt, 5 * ( before.tetrahedra.size() / 4 ) );
            ASSERT_EQ( r.value().parent_tetrahedra.size(), nt );
            for ( std::size_t t = 0; t < nt; ++t )
            {
                const index_t p = r.value().parent_tetrahedra[ t ];
                ASSERT_LT( p, before.tetrahedra.size() / 4 );
                const double target = sizes[ p ] > 0 ? sizes[ p ] : 0.4;
                EXPECT_LE( longest_edge( after, t ), target * ( 1 + 1e-12 ) ) << t;
            }
            EXPECT_NEAR( total_volume( after ), total_volume( before ), 1e-9 * total_volume( before ) );
            // All vertices at x > 1.5 + 3 h.
            const auto kept = tetrahedra_of( after );
            std::size_t far = 0;
            for ( std::size_t t = 0; t < before.tetrahedra.size() / 4; ++t )
            {
                bool right = true;
                for ( std::size_t i = 0; i < 4; ++i )
                    right = right && vertex( before, before.tetrahedra[ 4 * t + i ] )[ 0 ] > 2.7;
                if ( !right ) continue;
                ++far;
                EXPECT_TRUE( kept.count( { before.tetrahedra[ 4 * t ], before.tetrahedra[ 4 * t + 1 ],
                                           before.tetrahedra[ 4 * t + 2 ], before.tetrahedra[ 4 * t + 3 ] } ) );
            }
            EXPECT_GT( far, 50u );
        }

        TEST( Adapt, ParentsContainTheCentroids )
        {
            const auto m = test::star_prism_mesh( 5 );
            const auto g = generate( m.view(), coarse( 0.4 ) );
            ASSERT_TRUE( g );
            adapt_options a;
            a.refinement.size.global_size = 0.2;
            const auto r = refine_mesh( g.value().mesh, m.view(), a );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& before = g.value().mesh;
            const tet_mesh& after = r.value().mesh;
            for ( std::size_t t = 0; t < after.tetrahedra.size() / 4; ++t )
            {
                const point c = centroid( after, t );
                const index_t p = r.value().parent_tetrahedra[ t ];
                point q[ 4 ];
                for ( std::size_t i = 0; i < 4; ++i ) q[ i ] = vertex( before, before.tetrahedra[ 4 * p + i ] );
                const double v = volume( q[ 0 ], q[ 1 ], q[ 2 ], q[ 3 ] );
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    point r4[ 4 ] = { q[ 0 ], q[ 1 ], q[ 2 ], q[ 3 ] };
                    r4[ i ] = c;
                    EXPECT_GE( volume( r4[ 0 ], r4[ 1 ], r4[ 2 ], r4[ 3 ] ) / v, -1e-9 ) << t;
                }
            }
        }

        // The statistics must agree with the mesh.
        template <typename Statistics>
        void expect_statistics_of( const adapt_result<Statistics>& r )
        {
            const tet_mesh& mesh = r.mesh;
            EXPECT_EQ( r.statistics.steiner_points, mesh.steiner_points.size() );
            EXPECT_EQ( r.statistics.tetrahedra, mesh.tetrahedra.size() / 4 );
            const std::set<std::int32_t> regions( mesh.tetrahedron_regions.begin(), mesh.tetrahedron_regions.end() );
            EXPECT_EQ( r.statistics.regions, regions.size() );
            std::size_t inverted = 0;
            for ( std::size_t t = 0; t < mesh.tetrahedra.size(); t += 4 )
            {
                std::array<geometry::point3d, 4> p;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const std::size_t v = mesh.tetrahedra[ t + i ];
                    p[ i ] = { mesh.coordinates[ 3 * v ], mesh.coordinates[ 3 * v + 1 ],
                               mesh.coordinates[ 3 * v + 2 ] };
                }
                if ( geometry::orient3d( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] ) != geometry::sign::positive ) ++inverted;
            }
            EXPECT_EQ( r.statistics.rounding.inverted_after, inverted );
        }

        TEST( Adapt, StatisticsDescribeTheResult )
        {
            // Without the repair, some tetrahedra are inverted by rounding.
            const auto m = test::ellipsoid_mesh( 10, 20, 2.0, 1.0, 0.5 );
            auto o = coarse( 0.4, false );
            o.refinement.max_radius_edge_ratio = 2.0;
            o.repair_rounding = false;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            ASSERT_GT( g->statistics.rounding.inverted_after, 0u );
            adapt_options a;
            a.refinement.size.global_size = 0.3;
            a.repair_rounding = false;
            a.threads = 2;
            const auto r = refine_mesh( g->mesh, m.view(), a );
            ASSERT_TRUE( r ) << r.error().message;
            expect_statistics_of( *r );
            EXPECT_GT( r->statistics.refinement.interior_points, 0u );
            EXPECT_GT( r->statistics.rounding.inverted_after, 0u );
            a.repair_rounding = true;
            const auto repaired = refine_mesh( g->mesh, m.view(), a );
            ASSERT_TRUE( repaired ) << repaired.error().message;
            expect_statistics_of( *repaired );
            EXPECT_GT( repaired->statistics.rounding.inverted_before_repair, 0u );
            coarsen_options c;
            c.size.global_size = 0.8;
            c.threads = 2;
            const auto coarsened = coarsen_mesh( g->mesh, m.view(), c );
            ASSERT_TRUE( coarsened ) << coarsened.error().message;
            expect_statistics_of( *coarsened );
            EXPECT_GT( coarsened->statistics.coarsening.removed_interior, 0u );
        }

        TEST( Adapt, TwoRoundsAndUnmergedFacets )
        {
            // Refined twice.
            for ( const bool merge : { true, false } )
            {
                const auto m = test::box_mesh();
                const auto g = generate( m.view(), coarse( 0.5, merge ) );
                ASSERT_TRUE( g );
                adapt_options a;
                a.refinement.size.global_size = 0.3;
                auto r1 = refine_mesh( g.value().mesh, m.view(), a );
                ASSERT_TRUE( r1 ) << r1.error().message;
                a.refinement.size.global_size = 0.2;
                auto r2 = refine_mesh( r1.value().mesh, m.view(), a );
                ASSERT_TRUE( r2 ) << r2.error().message;
                size_field f;
                f.global_size = 0.2;
                EXPECT_EQ( analyze_size( r2.value().mesh, f ).oversized, 0u ) << merge;
                EXPECT_EQ( r2.value().statistics.regions, g.value().statistics.regions );
                EXPECT_NEAR( total_volume( r2.value().mesh ), 1.0, 1e-12 );
                // The mesh given to the second call.
                for ( index_t p : r2.value().parent_tetrahedra ) EXPECT_LT( p, r1.value().mesh.tetrahedra.size() / 4 );
            }
        }

        TEST( Adapt, CoplanarGroupsStayFacets )
        {
            // The edges inside a cap are no constraints, so there is no acute corner.
            const auto m = test::cylinder_mesh( 48, 1.0, 2.0 );
            const auto g = generate( m.view(), coarse( 0.4 ) );
            ASSERT_TRUE( g );
            adapt_options a;
            a.refinement.size.global_size = 0.15;
            const auto r = refine_mesh( g.value().mesh, m.view(), a );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_TRUE( r.value().mesh.diagnostics.protected_vertices.empty() );
            quality_targets q;
            q.max_radius_edge_ratio = 2.0;
            EXPECT_EQ( analyze( r.value().mesh, q ).radius_edge_violations, 0u );
            size_field f;
            f.global_size = 0.15;
            EXPECT_EQ( analyze_size( r.value().mesh, f ).oversized, 0u );
        }

        TEST( Adapt, DoesNotDependOnTheThreadCount )
        {
            const auto m = test::hollow_box_mesh();
            const auto g = generate( m.view(), coarse( 0.5 ) );
            ASSERT_TRUE( g );
            const auto sizes = sizes_left_of( g.value().mesh, 1.5, 0.2 );
            adapt_options a;
            a.element_sizes = sizes;
            a.optimization.enabled = true;
            a.threads = 1;
            const auto r1 = refine_mesh( g.value().mesh, m.view(), a );
            a.threads = 3;
            const auto r3 = refine_mesh( g.value().mesh, m.view(), a );
            ASSERT_TRUE( r1 );
            ASSERT_TRUE( r3 );
            EXPECT_EQ( r1.value().mesh.tetrahedra, r3.value().mesh.tetrahedra );
            EXPECT_EQ( r1.value().mesh.coordinates, r3.value().mesh.coordinates );
            EXPECT_EQ( r1.value().parent_tetrahedra, r3.value().parent_tetrahedra );
        }

        // If they did, the constraints near the poles would be split again and again.
        TEST( Adapt, GivenPointsDoNotSplitConstraintsNearProtection )
        {
            const auto m = test::uv_sphere_mesh( 20, 40 );
            const auto g = generate( m.view(), coarse( 0.4 ) );
            ASSERT_TRUE( g );
            const std::size_t n = g.value().mesh.tetrahedra.size() / 4;
            std::vector<double> xs( n );
            for ( std::size_t t = 0; t < n; ++t ) xs[ t ] = centroid( g.value().mesh, t )[ 0 ];
            auto sorted = xs;
            std::nth_element( sorted.begin(), sorted.begin() + static_cast<std::ptrdiff_t>( n / 2 ), sorted.end() );
            const double cut = sorted[ n / 2 ];
            quality_targets q;
            q.max_radius_edge_ratio = 2.0;
            // Single meshes differ a lot.
            std::size_t bad = 0, bad_direct = 0;
            for ( const double h : { 0.155, 0.16, 0.17 } )
            {
                const auto sizes = sizes_left_of( g.value().mesh, cut, h );
                adapt_options a;
                a.refinement = coarse( 0.4 ).refinement;
                a.element_sizes = sizes;
                a.threads = 2;
                const auto r = refine_mesh( g.value().mesh, m.view(), a );
                auto o = coarse( 0.4 );
                o.refinement.size.function = [ cut, h ]( const std::array<double, 3>& p, std::int32_t )
                {
                    return p[ 0 ] < cut ? h : 0.4;
                };
                const auto direct = generate( m.view(), o );
                ASSERT_TRUE( r );
                ASSERT_TRUE( direct );
                bad += analyze( r.value().mesh, q ).radius_edge_violations;
                bad_direct += analyze( direct.value().mesh, q ).radius_edge_violations;
            }
            ASSERT_GT( bad_direct, 0U );
            EXPECT_LT( static_cast<double>( bad ), 1.3 * static_cast<double>( bad_direct ) )
                << bad << " / " << bad_direct;
        }

        TEST( Adapt, RejectsMeshesThatDoNotMatch )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), coarse( 0.5 ) );
            ASSERT_TRUE( g );
            adapt_options a;
            // Another input surface.
            const auto other = test::hollow_box_mesh();
            auto r = refine_mesh( g.value().mesh, other.view(), a );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            // A wrong length.
            const std::vector<double> sizes( 3, 0.1 );
            a.element_sizes = sizes;
            r = refine_mesh( g.value().mesh, m.view(), a );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            a.element_sizes = {};
            // An inverted tetrahedron.
            auto bad = g.value().mesh;
            std::swap( bad.tetrahedra[ 0 ], bad.tetrahedra[ 1 ] );
            r = refine_mesh( bad, m.view(), a );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            // A point moved off its record.
            auto moved = g.value().mesh;
            ASSERT_FALSE( moved.steiner_points.empty() );
            for ( std::size_t k = 0; k < moved.steiner_points.size(); ++k )
            {
                if ( moved.steiner_points[ k ].kind != steiner_kind::segment ) continue;
                moved.steiner_points[ k ].t = moved.steiner_points[ k ].t < 0.5 ? 0.75 : 0.25;
                break;
            }
            r = refine_mesh( moved, m.view(), a );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
        }

        TEST( Adapt, GenerateAndRefineMeshRejectTheSameOptions )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), coarse( 0.5 ) );
            ASSERT_TRUE( g );
            const auto expect_rejected = [ & ]( const char* what, auto change )
            {
                generate_options o = coarse( 0.5 );
                o.optimization.enabled = true;
                change( o );
                adapt_options a;
                a.refinement = o.refinement;
                a.optimization = o.optimization;
                const auto made = generate( m.view(), o );
                const auto refined = refine_mesh( g->mesh, m.view(), a );
                ASSERT_FALSE( made ) << what;
                ASSERT_FALSE( refined ) << what;
                for ( const error& e : { made.error(), refined.error() } )
                {
                    EXPECT_EQ( e.code, error_code::invalid_input ) << what;
                    EXPECT_EQ( e.stage, failure_stage::input_validation ) << what;
                    EXPECT_NE( e.message.find( what ), std::string::npos ) << e.message;
                }
            };
            for ( const double bad : { -1.0, std::nan( "" ) } )
            {
                expect_rejected( "max_radius_edge_ratio",
                                 [ & ]( generate_options& o )
                                 {
                                     o.refinement.max_radius_edge_ratio = bad;
                                 } );
                expect_rejected( "feature_size_factor",
                                 [ & ]( generate_options& o )
                                 {
                                     o.refinement.feature_size_factor = bad;
                                 } );
                expect_rejected( "global_size",
                                 [ & ]( generate_options& o )
                                 {
                                     o.refinement.size.global_size = bad;
                                 } );
                expect_rejected( "min_dihedral_deg",
                                 [ & ]( generate_options& o )
                                 {
                                     o.optimization.min_dihedral_deg = bad;
                                 } );
            }
        }
    } // namespace
} // namespace tetramesh
