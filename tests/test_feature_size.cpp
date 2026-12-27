#include "meshes.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/refine/feature_size.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace tetramesh
{
    namespace
    {
        std::vector<geometry::point3d> points_of( const test::mesh& m )
        {
            std::vector<geometry::point3d> p;
            for ( std::size_t i = 0; i + 2 < m.coords.size(); i += 3 )
                p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
            return p;
        }

        // Eight tetrahedra around p.
        refine::meshed_directions all_from( const geometry::point3d& p )
        {
            refine::meshed_directions all( p );
            for ( const double x : { -1.0, 1.0 } )
                for ( const double y : { -1.0, 1.0 } )
                    for ( const double z : { -1.0, 1.0 } )
                        all.add( { p[ 0 ] + x, p[ 1 ], p[ 2 ] }, { p[ 0 ], p[ 1 ] + y, p[ 2 ] },
                                 { p[ 0 ], p[ 1 ], p[ 2 ] + z } );
            return all;
        }

        double size_at( const refine::feature_field& f, const geometry::point3d& p, double limit )
        {
            return f.at( p, limit, all_from( p ) );
        }

        std::vector<double> sizes_at_input_vertices( const refine::feature_field& f, const geometry::point_store& s,
                                                     unsigned threads )
        {
            const auto all = [ & ]( index_t v )
            {
                return all_from( s.approx( v ) );
            };
            return f.at_input_vertices( all, threads );
        }

        TEST( FeatureSize, AtTheVerticesOfABoxAndAThinPlate )
        {
            // The nearest part without the corner is a diagonal, or an edge if all
            // diagonals start at the corner.
            {
                const auto m = test::box_mesh();
                const geometry::point_store s( points_of( m ) );
                const refine::feature_field f( s, m.tris );
                std::size_t near = 0;
                for ( const double d : sizes_at_input_vertices( f, s, 1 ) )
                {
                    EXPECT_TRUE( std::abs( d - std::sqrt( 0.5 ) ) < 1e-12 || std::abs( d - 1.0 ) < 1e-12 ) << d;
                    near += d < 0.9 ? 1 : 0;
                }
                EXPECT_GE( near, 4u );
            }
            // A plate: the thickness everywhere.
            {
                const auto m = test::box_mesh( 0, 0, 0, 4, 4, 0.1 );
                const geometry::point_store s( points_of( m ) );
                const refine::feature_field f( s, m.tris );
                const auto one = sizes_at_input_vertices( f, s, 1 );
                EXPECT_EQ( one, sizes_at_input_vertices( f, s, 3 ) );
                for ( const double d : one )
                {
                    EXPECT_LE( d, 0.1 + 1e-12 );
                    EXPECT_GT( d, 0.05 );
                }
                const double inf = std::numeric_limits<double>::infinity();
                EXPECT_NEAR( size_at( f, { 2, 2, 0.1 }, inf ), 0.1, 1e-12 );   // on the top face
                EXPECT_NEAR( size_at( f, { 2, 2, 0.03 }, inf ), 0.07, 1e-12 ); // inside: the farther face
                EXPECT_NEAR( size_at( f, { 2, 2, 1.1 }, inf ), 1.1, 1e-12 );   // outside the bounding box
                EXPECT_GE( size_at( f, { 2, 2, 0.1 }, 0.05 ), 0.1 - 1e-12 );   // a limit never lowers the value
            }
        }

        TEST( FeatureSize, OnTheEdgeOfAThinPlate )
        {
            // Top and side are both at distance 0 there, and only the side touches the bottom.
            // The result must not depend on which of them counts as the nearest.
            const auto m = test::box_mesh( 0, 0, 0, 4, 4, 0.1 );
            for ( const double tilt : { 0.0, 0.3, 0.7, 1.1 } )
            {
                const auto place = [ & ]( const geometry::point3d& p ) -> geometry::point3d
                {
                    return { std::cos( tilt ) * p[ 0 ] - std::sin( tilt ) * p[ 2 ], p[ 1 ],
                             std::sin( tilt ) * p[ 0 ] + std::cos( tilt ) * p[ 2 ] };
                };
                std::vector<geometry::point3d> points = points_of( m );
                for ( auto& p : points ) p = place( p );
                const geometry::point_store s( points );
                const refine::feature_field f( s, m.tris );
                const double inf = std::numeric_limits<double>::infinity();
                for ( const double x : { 1.0, 1.7, 2.9 } )
                    for ( const double y : { 0.0, 4.0 } )
                        for ( const double z : { 0.0, 0.1 } )
                            for ( const double limit : { inf, 0.15 } )
                                EXPECT_NEAR( size_at( f, place( { x, y, z } ), limit ), 0.1, 1e-9 )
                                    << tilt << " " << x << " " << y;
            }
        }

        TEST( FeatureSize, OnlyPartsInTheMeshedDirectionsCount )
        {
            // Two boxes with a gap of 0.01, seen from the top of the lower one.
            test::mesh m = test::box_mesh();
            m.append( test::box_mesh( 0, 0, 1.01 ) );
            const geometry::point_store s( points_of( m ) );
            const refine::feature_field f( s, m.tris );
            const double inf = std::numeric_limits<double>::infinity();
            const geometry::point3d p{ 0.5, 0.5, 1 };
            EXPECT_NEAR( size_at( f, p, inf ), 0.01, 1e-12 );
            refine::meshed_directions below( p );
            below.add( { 0, 0, 1 }, { 2, 0.5, 1 }, { 0.5, 0.5, 0 } );
            below.add( { 0, 1, 1 }, { 0, 0, 1 }, { 0.5, 0.5, 0 } );
            below.add( { 2, 0.5, 1 }, { 0, 1, 1 }, { 0.5, 0.5, 0 } );
            EXPECT_TRUE( below.contain( { 1, 1, 0 } ) );
            EXPECT_TRUE( below.contain( { 0, 0, -1 } ) );
            EXPECT_FALSE( below.contain( { 0, 0, 1 } ) );
            EXPECT_GT( f.at( p, inf, below ), 0.4 );
        }

        TEST( FeatureSize, FlatTetrahedraHaveNoDirections )
        {
            // Four points in one plane, up to rounding.
            for ( const double offset : { 0.0, 1e-10 } )
            {
                refine::meshed_directions flat( { 0.5, offset, 1 } );
                flat.add( { 1, 0, 1 }, { 1, 0, 0 }, { 0, 0, 0 } );
                EXPECT_FALSE( flat.contain( { 0, 0, 1 } ) ) << offset;
            }
            // A thin one has.
            refine::meshed_directions thin( { 0, 0, 0 } );
            thin.add( { 1, 0, 0 }, { 1, 1e-3, 0 }, { 1, 0, 1e-3 } );
            EXPECT_TRUE( thin.contain( { 1, 2e-4, 2e-4 } ) );
            EXPECT_FALSE( thin.contain( { 1, 1e-2, 0 } ) );
        }

        TEST( FeatureSize, AVertexNextToTheOppositeEdgeOfItsOwnTriangle )
        {
            // The obtuse vertex is close to the opposite edge.
            test::mesh m;
            const index_t a = m.add_vertex( 0, 0, 0 ), b = m.add_vertex( 2, 0, 0 ), c = m.add_vertex( 1, 0.01, 0 ),
                          d = m.add_vertex( 1, 0, 1 );
            m.add_triangle( a, c, b );
            m.add_triangle( a, b, d );
            m.add_triangle( b, c, d );
            m.add_triangle( c, a, d );
            const geometry::point_store s( points_of( m ) );
            const auto size = sizes_at_input_vertices( refine::feature_field( s, m.tris ), s, 1 );
            EXPECT_NEAR( size[ c ], 0.01, 1e-12 );
            EXPECT_GT( size[ d ], 0.9 );
        }

        generate_options refined( double h, double factor )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.max_radius_edge_ratio = 2.0;
            o.refinement.size.global_size = h;
            o.refinement.feature_size_factor = factor;
            o.merge_coplanar_facets = true;
            return o;
        }

        TEST( FeatureSize, TheWidthOfAGapIsNotAFeature )
        {
            const double gap = 0.001;
            test::mesh m = test::box_mesh();
            m.append( test::box_mesh( 0.1, 0.2, 1 + gap ) );
            const auto r = generate( m.view(), refined( 0.3, 0.125 ) );
            ASSERT_TRUE( r );
            const tet_mesh& mesh = r.value().mesh;
            std::size_t at_gap = 0;
            for ( std::size_t v = 0; v < mesh.coordinates.size() / 3; ++v )
            {
                const double z = mesh.coordinates[ 3 * v + 2 ];
                if ( z != 1 && z != 1 + gap ) continue;
                ++at_gap;
                EXPECT_GT( mesh.diagnostics.feature_size[ v ], 5 * gap ) << v;
            }
            EXPECT_GT( at_gap, 50u );
        }

        TEST( FeatureSize, LocalFloorStopsCascades )
        {
            // The local floor saves points, at almost no cost for the targets.
            const auto m = test::star_prism_mesh( 5 );
            const auto off = generate( m.view(), refined( 0.3, 0 ) );
            const auto on = generate( m.view(), refined( 0.3, 0.125 ) );
            ASSERT_TRUE( off );
            ASSERT_TRUE( on );
            EXPECT_LT( 3 * on.value().mesh.steiner_points.size(), 2 * off.value().mesh.steiner_points.size() );
            size_field f;
            f.global_size = 0.3;
            // Giving up a subfacet can leave a few.
            const auto oversized = analyze_size( on.value().mesh, f ).oversized;
            EXPECT_LT( 300 * oversized, on.value().statistics.tetrahedra );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            EXPECT_LE( analyze( on.value().mesh, t ).radius_edge_violations,
                       analyze( off.value().mesh, t ).radius_edge_violations );
        }

        TEST( FeatureSize, UnmetReportNamesTheLocalFloor )
        {
            const auto m = test::star_prism_mesh( 5 );
            auto opt = refined( 0.3, 0.125 );
            auto r = generate( m.view(), opt );
            // Without optimization, some tetrahedra are too flat for its target.
            opt.optimization.enabled = true;
            ASSERT_TRUE( r );
            tet_mesh& mesh = r.value().mesh;
            ASSERT_EQ( mesh.diagnostics.feature_size.size(), mesh.coordinates.size() / 3 );
            for ( const double s : mesh.diagnostics.feature_size ) EXPECT_GT( s, 0.0 );
            const auto floor = static_cast<std::size_t>( unmet_cause::feature_floor );
            const auto other = static_cast<std::size_t>( unmet_cause::other );
            const auto with = report_unmet( mesh, opt, r.value().statistics.refinement );
            mesh.diagnostics.feature_size.clear();
            const auto without = report_unmet( mesh, opt, r.value().statistics.refinement );
            EXPECT_GT( with.by_cause[ floor ], without.by_cause[ floor ] );
            EXPECT_LT( with.by_cause[ other ], without.by_cause[ other ] );
            const auto off = generate( m.view(), refined( 0.3, 0 ) );
            ASSERT_TRUE( off );
            EXPECT_TRUE( off.value().mesh.diagnostics.feature_size.empty() );
        }

        TEST( FeatureSize, MidpointNextToGivenUpSubfacets )
        {
            // The midpoint of the longest edge is inserted if all subfacets it encroaches
            // on were given up.
            const auto m = test::star_prism_mesh( 5 );
            const auto r = generate( m.view(), refined( 0.15, 0.125 ) );
            ASSERT_TRUE( r );
            size_field f;
            f.global_size = 0.15;
            EXPECT_LT( 700 * analyze_size( r.value().mesh, f ).oversized, r.value().statistics.tetrahedra );
        }

        TEST( FeatureSize, RoundsWithoutTheLocalFloor )
        {
            // The rounds must work without the local floor.
            const auto m = test::star_prism_mesh( 5 );
            auto opt = refined( 0.3, 0 );
            opt.refinement.regions = 4;
            opt.threads = 2;
            const auto r = generate( m.view(), opt );
            ASSERT_TRUE( r );
            EXPECT_GT( r.value().statistics.refinement.parallel_rounds, 0u );
            EXPECT_TRUE( r.value().mesh.diagnostics.feature_size.empty() );
        }

        TEST( FeatureSize, InvalidFactorIsRejected )
        {
            for ( const double factor : { -0.1, std::nan( "" ), std::numeric_limits<double>::infinity() } )
            {
                const auto r = generate( test::box_mesh().view(), refined( 0.5, factor ) );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
                EXPECT_EQ( r.error().stage, failure_stage::input_validation );
            }
        }
    } // namespace
} // namespace tetramesh
