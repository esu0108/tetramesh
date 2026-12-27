#include "det_math.hpp"
#include "meshes.hpp"
#include "tetramesh/constrained/segment_recovery.hpp"
#include "tetramesh/delaunay/validate.hpp"

#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    namespace
    {
        using delaunay::triangulation;

        struct shape
        {
            std::string name;
            test::mesh m;
        };

        std::vector<geometry::point3d> points_of( const test::mesh& m )
        {
            std::vector<geometry::point3d> p;
            for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
                p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
            return p;
        }

        std::vector<shape> shapes()
        {
            test::mesh two = test::box_mesh();
            two.append( test::box_mesh( 1.5, 0.2, 0.1, 0.5, 0.5, 0.5 ) );
            return {
                { "tetrahedron", test::tetrahedron_mesh() },
                { "cube", test::box_mesh() },
                { "thin slab", test::box_mesh( 0, 0, 0, 100, 3, 0.01 ) },
                { "sphere", test::uv_sphere_mesh( 8, 16 ) },
                { "hollow box", test::hollow_box_mesh() },
                { "two boxes", two },
                { "star prism", test::star_prism_mesh() },
                { "needle cone", test::needle_cone_mesh() },
                { "flat star", test::star_prism_mesh( 7, 3.0, 0.4, 0.05 ) },
            };
        }

        // The points must lie exactly on their segment, in order.
        void check_recovered( const triangulation& tr, const segment_recovery_result& r, const std::string& name )
        {
            const auto& store = tr.store();
            // From the tetrahedra, independent of has_edge().
            std::set<std::pair<index_t, index_t>> edges;
            for ( const auto& t : tr.finite_tetrahedra() )
                for ( int i = 0; i < 4; ++i )
                    for ( int j = i + 1; j < 4; ++j )
                        edges.insert(
                            { std::min( t[ static_cast<std::size_t>( i ) ], t[ static_cast<std::size_t>( j ) ] ),
                              std::max( t[ static_cast<std::size_t>( i ) ], t[ static_cast<std::size_t>( j ) ] ) } );
            for ( const auto& ch : r.chains )
            {
                ASSERT_TRUE( chain_is_recovered( tr, ch ) ) << name;
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                {
                    const index_t u = ch.vertices[ k ], v = ch.vertices[ k + 1 ];
                    ASSERT_TRUE( edges.count( { std::min( u, v ), std::max( u, v ) } ) )
                        << name << ": subsegment is not an edge";
                }
                ASSERT_EQ( ch.vertices.front(), ch.seg.a );
                ASSERT_EQ( ch.vertices.back(), ch.seg.b );
                for ( std::size_t k = 1; k + 1 < ch.vertices.size(); ++k )
                {
                    const index_t v = ch.vertices[ k ];
                    ASSERT_FALSE( store.is_explicit( v ) );
                    const auto& q = store.segment_point( v );
                    ASSERT_EQ( q.a, ch.seg.a );
                    ASSERT_EQ( q.b, ch.seg.b );
                    ASSERT_EQ( q.t, ch.params[ k ] );
                    ASSERT_LT( ch.params[ k - 1 ], ch.params[ k ] );
                }
            }
            const auto c = delaunay::check_triangulation( tr, delaunay::check_level::local );
            EXPECT_TRUE( c.ok ) << name << ": " << c.message;
        }

        TEST( SegmentRecovery, AllTestShapes )
        {
            std::size_t total_steiner = 0;
            for ( const auto& s : shapes() )
            {
                ASSERT_TRUE( validate_surface( s.m.view() ).value().is_valid() ) << s.name;
                auto tr = triangulation::build( points_of( s.m ) ).value();
                const auto segs = segments_of_triangles( s.m.tris );
                auto r = recover_segments( tr, segs );
                ASSERT_TRUE( r.has_value() ) << s.name << ": " << r.error().message;
                check_recovered( tr, r.value(), s.name );
                total_steiner += r.value().statistics.steiner_points;
                RecordProperty( s.name + "_steiner", static_cast<int>( r.value().statistics.steiner_points ) );
            }
            EXPECT_GT( total_steiner, 0u ); // the splitting was used
        }

        TEST( SegmentRecovery, SmallShapesGlobalCheck )
        {
            for ( const auto& s : { test::star_prism_mesh(), test::needle_cone_mesh( 12, 0.1, 5.0 ),
                                    test::box_mesh( 0, 0, 0, 50, 1, 0.02 ) } )
            {
                auto tr = triangulation::build( points_of( s ) ).value();
                auto r = recover_segments( tr, segments_of_triangles( s.tris ) );
                ASSERT_TRUE( r.has_value() ) << r.error().message;
                const auto c = delaunay::check_triangulation( tr, delaunay::check_level::global );
                EXPECT_TRUE( c.ok ) << c.message;
            }
        }

        TEST( SegmentRecovery, ConvexNeedleConeNeedsNoSteinerPoints )
        {
            // Every edge is on the hull.
            const auto m = test::needle_cone_mesh( 32, 0.05, 20.0 );
            auto tr = triangulation::build( points_of( m ) ).value();
            auto r = recover_segments( tr, segments_of_triangles( m.tris ) );
            ASSERT_TRUE( r.has_value() ) << r.error().message;
            EXPECT_EQ( r.value().statistics.initially_missing, 0u );
            EXPECT_EQ( r.value().statistics.steiner_points, 0u );
        }

        TEST( SegmentRecovery, ConcaveTallStarNeedsSteinerPointsAndTerminates )
        {
            const auto m = test::star_prism_mesh( 5, 2.0, 0.3, 20.0 );
            auto tr = triangulation::build( points_of( m ) ).value();
            auto r = recover_segments( tr, segments_of_triangles( m.tris ) );
            ASSERT_TRUE( r.has_value() ) << r.error().message;
            EXPECT_GT( r.value().statistics.initially_missing, 0u );
            EXPECT_GT( r.value().statistics.steiner_points, 0u );
            check_recovered( tr, r.value(), "tall star" );
        }

        // Segments from one point with tiny angles between them, and points close to all of them.
        TEST( SegmentRecovery, NarrowFansNeedFewPoints )
        {
            constexpr index_t segments = 5;
            for ( const double width : { 1e-3, 1e-4, 1e-5, 1e-6, 1e-7 } )
            {
                std::vector<geometry::point3d> points{ { 0, 0, 0 } };
                std::vector<segment> list;
                for ( index_t i = 0; i < segments; ++i )
                {
                    points.push_back( { 1 + 0.7 * width * i, width * i, width * ( i % 2 ) } );
                    list.push_back( { 0, i + 1 } );
                    if ( i > 0 ) list.push_back( { i, i + 1 } );
                }
                for ( const double x : { 0.3, 0.43, 0.56, 0.69 } )
                    points.insert(
                        points.end(),
                        { { x, 0.02, 0.006 }, { x, -0.02, 0.004 }, { x, 0.002, 0.02 }, { x, -0.004, -0.02 } } );
                auto tr = triangulation::build( points );
                ASSERT_TRUE( tr );
                const auto r = recover_segments( tr.value(), list );
                ASSERT_TRUE( r ) << width << ": " << r.error().message;
                check_recovered( tr.value(), r.value(), "fan" );
                EXPECT_EQ( r->statistics.initially_missing, segments );
                EXPECT_LE( r->statistics.steiner_points, 40u ) << width;
            }
        }

        // The edges and diagonals of long, narrow quadrilaterals around a cylinder, with points
        // around the middle.
        TEST( SegmentRecovery, RowsOfNarrowQuadrilateralsNeedFewPoints )
        {
            for ( const index_t n : { 60u, 88u, 120u } )
            {
                std::vector<geometry::point3d> points;
                const auto add_ring = [ & ]( double radius, double z )
                {
                    for ( index_t i = 0; i < n; ++i )
                    {
                        const auto [ sine, cosine ] = test::sin_cos_turns( static_cast<double>( i ) / n );
                        points.push_back( { radius * cosine, radius * sine, z } );
                    }
                };
                add_ring( 0.82, -1 );
                add_ring( 0.82, 1 );
                add_ring( 1, -0.4 );
                add_ring( 1, 0.4 );
                std::vector<segment> list;
                for ( index_t i = 0; i < n; ++i )
                {
                    list.push_back( { i, n + i } );
                    list.push_back( { i, n + ( i + 1 ) % n } );
                }
                auto tr = triangulation::build( points );
                ASSERT_TRUE( tr );
                const auto r = recover_segments( tr.value(), list );
                ASSERT_TRUE( r ) << n << ": " << r.error().message;
                check_recovered( tr.value(), r.value(), "row" );
                EXPECT_EQ( r->statistics.initially_missing, 2 * n );
                EXPECT_LE( r->statistics.steiner_points, 10 * n ) << n;
            }
        }

        TEST( SegmentRecovery, BudgetExhaustionIsReported )
        {
            const auto m = test::star_prism_mesh( 5, 2.0, 0.3, 20.0 );
            auto tr = triangulation::build( points_of( m ) ).value();
            segment_recovery_options opt;
            opt.max_steiner_points = 1;
            auto r = recover_segments( tr, segments_of_triangles( m.tris ), opt );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::boundary_recovery_failure );
            EXPECT_NE( r.error().message.find( "not recovered" ), std::string::npos ) << r.error().message;
        }

        TEST( SegmentRecovery, InvalidSegments )
        {
            const auto m = test::box_mesh();
            auto tr = triangulation::build( points_of( m ) ).value();
            const segment bad[] = { { 0, 0 } };
            auto r = recover_segments( tr, bad );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            const segment out_of_range[] = { { 0, 99 } };
            EXPECT_FALSE( recover_segments( tr, out_of_range ).has_value() );
        }

        TEST( SegmentRecovery, SegmentsOfTrianglesAreUnique )
        {
            const auto m = test::box_mesh();
            const auto s = segments_of_triangles( m.tris );
            EXPECT_EQ( s.size(), 18u ); // 12 edges + 6 diagonals
            for ( const auto& x : s ) EXPECT_LT( x.a, x.b );
        }
    } // namespace
} // namespace tetramesh::constrained
