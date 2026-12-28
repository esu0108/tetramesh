#include "meshes.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <vector>

namespace tetramesh
{
    namespace
    {
        constexpr double inf = std::numeric_limits<double>::infinity();

        TEST( SizeField, EmptyFieldHasNoLimit )
        {
            const size_field f;
            EXPECT_TRUE( check_size_field( f ) );
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), inf );
        }

        TEST( SizeField, SmallestApplicableConstraintWins )
        {
            size_field f;
            f.global_size = 1.0;
            f.balls.push_back( { { 0, 0, 0 }, 1.0, 0.5 } );
            f.boxes.push_back( { { 2, 2, 2 }, { 3, 3, 3 }, 0.25 } );
            f.regions.push_back( { 7, 0.8 } );
            ASSERT_TRUE( check_size_field( f ) );
            EXPECT_EQ( evaluate_size( f, { 5, 5, 5 }, 0 ), 1.0 );     // global only
            EXPECT_EQ( evaluate_size( f, { 0.6, 0.8, 0 }, 0 ), 0.5 ); // on the sphere
            EXPECT_EQ( evaluate_size( f, { 0.6, 0.81, 0 }, 0 ), 1.0 );
            EXPECT_EQ( evaluate_size( f, { 3, 2, 2.5 }, 0 ), 0.25 ); // on the boundary of the box
            EXPECT_EQ( evaluate_size( f, { 5, 5, 5 }, 7 ), 0.8 );    // region
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 7 ), 0.5 );
        }

        TEST( SizeField, FunctionResultIsIgnoredWhenNotPositiveFinite )
        {
            size_field f;
            f.function = []( const std::array<double, 3>& p, std::int32_t )
            {
                return p[ 0 ] > 0 ? 0.1 * p[ 0 ] : -1.0;
            };
            EXPECT_DOUBLE_EQ( evaluate_size( f, { 2, 0, 0 }, 0 ), 0.2 );
            EXPECT_EQ( evaluate_size( f, { -2, 0, 0 }, 0 ), inf );
            f.function = []( const std::array<double, 3>&, std::int32_t )
            {
                return std::nan( "" );
            };
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), inf );
            f.global_size = 3;
            EXPECT_EQ( evaluate_size( f, { 0, 0, 0 }, 0 ), 3.0 );
        }

        TEST( SizeField, InvalidFieldsAreRejected )
        {
            auto expect_bad = []( const size_field& f )
            {
                const auto r = check_size_field( f );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            };
            size_field a;
            a.global_size = -1;
            expect_bad( a );
            size_field b;
            b.balls.push_back( { { 0, 0, 0 }, -1, 1 } );
            expect_bad( b );
            size_field c;
            c.balls.push_back( { { 0, 0, 0 }, 1, 0 } );
            expect_bad( c );
            size_field d;
            d.boxes.push_back( { { 1, 0, 0 }, { 0, 1, 1 }, 1 } );
            expect_bad( d );
            size_field e;
            e.regions.push_back( { 0, std::nan( "" ) } );
            expect_bad( e );
            size_field g;
            g.global_size = inf;
            expect_bad( g );
        }

        using corners = std::array<std::array<double, 3>, 4>;

        TEST( SizeField, TetrahedronMeetsBallsAndBoxesAwayFromItsCentroid )
        {
            const corners t{ { { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 4 } } };
            const auto with_ball = [ & ]( const std::array<double, 3>& center, double radius )
            {
                size_field f;
                f.global_size = 9;
                f.balls.push_back( { center, radius, 0.5 } );
                return sizing::size_evaluator( f ).of_tetrahedron( t, 0 );
            };
            EXPECT_EQ( with_ball( { 0.2, 0.2, 0.2 }, 0.05 ), 0.5 ); // inside
            EXPECT_EQ( with_ball( { 0.2, 0.2, 0.2 }, 0 ), 0.5 );    // a point
            EXPECT_EQ( with_ball( { 1, 1, -0.25 }, 0.25 ), 0.5 );   // touches a face
            EXPECT_EQ( with_ball( { 1, 1, -0.25 }, 0.24 ), 9 );
            EXPECT_EQ( with_ball( { 2, -0.3, -0.4 }, 0.51 ), 0.5 ); // touches an edge
            EXPECT_EQ( with_ball( { 2, -0.3, -0.4 }, 0.49 ), 9 );
            EXPECT_EQ( with_ball( { 2, 2, 2 }, 1.1 ), 9 ); // in the bounding box only
            EXPECT_EQ( with_ball( { 2, 2, 2 }, 1.2 ), 0.5 );
            const auto with_box = [ & ]( const std::array<double, 3>& min, const std::array<double, 3>& max )
            {
                size_field f;
                f.boxes.push_back( { min, max, 0.5 } );
                return sizing::size_evaluator( f ).of_tetrahedron( t, 0 );
            };
            EXPECT_EQ( with_box( { 0.1, 0.1, 0.1 }, { 0.2, 0.2, 0.2 } ), 0.5 ); // inside
            EXPECT_EQ( with_box( { -1, 0.1, 0.1 }, { 5, 0.2, 0.2 } ), 0.5 );    // passes through
            EXPECT_EQ( with_box( { 1.3, 1.3, 1.3 }, { 3, 3, 3 } ), 0.5 );       // cuts a face
            EXPECT_EQ( with_box( { 1.4, 1.4, 1.4 }, { 3, 3, 3 } ), inf );       // in the bounding box only
            EXPECT_EQ( with_box( { -1, -1, -1 }, { 5, -0.1, 5 } ), inf );       // beside
        }

        TEST( SizeField, BoxBetweenTheEdgesOfATetrahedron )
        {
            // An edge of the tetrahedron passes the edge x = y = 1 of the box. Only a plane
            // along both edges separates them.
            const auto beside = []( double d )
            {
                return corners{
                    { { d - 5, d + 5, -4.5 }, { d + 5, d - 5, 5.5 }, { d + 4, d + 6, 2.5 }, { d + 6, d + 4, -1.5 } } };
            };
            size_field f;
            f.boxes = { { { 0, 0, 0 }, { 1, 1, 1 }, 0.5 } };
            EXPECT_EQ( sizing::size_evaluator( f ).of_tetrahedron( beside( 1.01 ), 0 ), inf );
            EXPECT_EQ( sizing::size_evaluator( f ).of_tetrahedron( beside( 0.99 ), 0 ), 0.5 );
        }

        TEST( SizeField, BallsAndBoxesAgreeOnPoints )
        {
            std::mt19937 rng( 3 );
            const auto random = [ & ]
            {
                return static_cast<double>( rng() ) * 0x1p-32;
            };
            const auto random_point = [ & ]
            {
                return std::array<double, 3>{ random(), random(), random() };
            };
            int inside = 0;
            for ( int i = 0; i < 20000; ++i )
            {
                const corners t{ { random_point(), random_point(), random_point(), random_point() } };
                const auto p = random_point();
                size_field ball, box;
                ball.balls.push_back( { p, 0, 0.5 } );
                box.boxes.push_back( { p, p, 0.5 } );
                const double h = sizing::size_evaluator( ball ).of_tetrahedron( t, 0 );
                ASSERT_EQ( h, sizing::size_evaluator( box ).of_tetrahedron( t, 0 ) );
                if ( h == 0.5 ) ++inside;
            }
            EXPECT_GT( inside, 100 );
        }

        using point = std::array<double, 3>;

        class random_points
        {
        public:
            double number() { return static_cast<double>( m_rng() ) * 0x1p-32; }
            point next( double low = 0, double high = 1 )
            {
                const auto x = [ & ]
                {
                    return low + ( high - low ) * number();
                };
                return { x(), x(), x() };
            }

        private:
            std::mt19937 m_rng{ 11 };
        };

        // Points of a triangle or tetrahedron, by a grid of barycentric coordinates.
        template <std::size_t N>
        std::vector<point> grid( const std::array<point, N>& simplex, int n )
        {
            std::vector<point> out;
            for ( int i = 0; i <= n; ++i )
                for ( int j = 0; i + j <= n; ++j )
                    for ( int k = 0; i + j + k <= n; ++k )
                    {
                        if ( N == 3 && i + j + k != n ) continue;
                        const std::array<int, 4> w{ i, j, k, n - i - j - k };
                        point p{ 0, 0, 0 };
                        for ( std::size_t c = 0; c < N; ++c )
                            for ( std::size_t d = 0; d < 3; ++d ) p[ d ] += w[ c ] * simplex[ c ][ d ] / n;
                        out.push_back( p );
                    }
            return out;
        }

        TEST( SizeField, PatchReachesTetrahedraWithinItsDistance )
        {
            random_points random;
            int apart = 0, meeting = 0;
            for ( int i = 0; i < 400; ++i )
            {
                const corners t{ { random.next(), random.next(), random.next(), random.next() } };
                const point shift{ random.number(), random.number() - 0.5, 0.3 };
                std::array<point, 3> triangle{ random.next( 0.1, 0.9 ), random.next( 0.1, 0.9 ),
                                               random.next( 0.1, 0.9 ) };
                for ( point& p : triangle )
                    for ( std::size_t d = 0; d < 3; ++d ) p[ d ] += i % 2 == 0 ? shift[ d ] : 0.0;
                if ( i % 5 == 0 ) triangle[ 2 ] = triangle[ 1 ]; // a segment
                double sampled = inf;
                for ( const point& p : grid( t, 10 ) )
                    for ( const point& q : grid( triangle, 10 ) )
                        sampled = std::min( sampled, std::hypot( p[ 0 ] - q[ 0 ], p[ 1 ] - q[ 1 ], p[ 2 ] - q[ 2 ] ) );
                const auto reached = [ & ]( double distance )
                {
                    size_field f;
                    f.patches = { { {}, {}, distance, 1e-3 } };
                    if ( i % 5 == 0 )
                        f.patches[ 0 ].segments = { { triangle[ 0 ], triangle[ 1 ] } };
                    else
                        f.patches[ 0 ].triangles = { triangle };
                    return sizing::size_evaluator( f ).of_tetrahedron( t, 0 ) == 1e-3;
                };
                // The grid finds a distance at most 0.2 above the true one.
                ASSERT_TRUE( reached( sampled ) ) << i;
                if ( sampled > 0.2 )
                {
                    ASSERT_FALSE( reached( sampled - 0.2 ) ) << i;
                    ++apart;
                }
                if ( reached( 0 ) ) ++meeting;
            }
            EXPECT_GT( apart, 30 );
            EXPECT_GT( meeting, 60 );
        }

        TEST( SizeField, PatchTouchesInEveryWay )
        {
            const corners t{ { { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 4 } } };
            const auto distance_0 = [ & ]( const std::array<point, 3>& triangle )
            {
                size_field f;
                f.patches = { { { triangle }, {}, 0, 0.5 } };
                return sizing::size_evaluator( f ).of_tetrahedron( t, 0 );
            };
            // A corner of the triangle inside; all of it; edges through faces; the
            // tetrahedron through the triangle; edges that cross; a shared corner.
            EXPECT_EQ( distance_0( { { { 0.5, 0.5, 0.5 }, { 9, 9, 9 }, { 9, 9, 8 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { 0.5, 0.5, 0.5 }, { 0.6, 0.5, 0.5 }, { 0.5, 0.6, 0.5 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { -1, 0.5, 0.5 }, { 9, 0.5, 0.5 }, { 9, 0.6, 0.5 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { -50, -50, 1 }, { 50, -50, 1 }, { 0, 90, 1 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { 2, -1, -1 }, { 2, 1, 1 }, { 2, 0, -9 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { 4, 0, 0 }, { 9, 1, 0 }, { 9, 0, 1 } } } ), 0.5 );
            EXPECT_EQ( distance_0( { { { 4.1, 0, 0 }, { 9, 1, 0 }, { 9, 0, 1 } } } ), inf );
            EXPECT_EQ( distance_0( { { { -50, -50, -0.1 }, { 50, -50, -0.1 }, { 0, 90, -0.1 } } } ), inf );
        }

        TEST( SizeField, PatchesOfManyTrianglesAgreeWithSingleOnes )
        {
            random_points random;
            size_field all;
            std::vector<size_field> single;
            all.patches = { { {}, {}, 0.05, 0.5 } };
            for ( int i = 0; i < 200; ++i )
            {
                const point a = random.next();
                std::array<point, 3> triangle{ a, a, a };
                triangle[ 1 ][ 0 ] += 0.05;
                triangle[ 2 ][ 1 ] += 0.05;
                all.patches[ 0 ].triangles.push_back( triangle );
                single.emplace_back().patches = { { { triangle }, {}, 0.05, 0.5 } };
            }
            size_field growing = all;
            growing.gradation = 0.7;
            int near = 0;
            for ( int i = 0; i < 500; ++i )
            {
                const point p = random.next();
                corners t{ { p, p, p, p } };
                for ( std::size_t k = 0; k < 3; ++k ) t[ k + 1 ][ k ] += 0.05;
                double at_point = inf, of_tetrahedron = inf;
                for ( const size_field& f : single )
                {
                    at_point = std::min( at_point, evaluate_size( f, p, 0 ) );
                    of_tetrahedron = std::min( of_tetrahedron, sizing::size_evaluator( f ).of_tetrahedron( t, 0 ) );
                }
                ASSERT_EQ( evaluate_size( all, p, 0 ), at_point );
                double grown = inf;
                for ( size_field f : single )
                {
                    f.gradation = 0.7;
                    grown = std::min( grown, evaluate_size( f, p, 0 ) );
                }
                ASSERT_EQ( evaluate_size( growing, p, 0 ), grown );
                ASSERT_EQ( sizing::size_evaluator( all ).of_tetrahedron( t, 0 ), of_tetrahedron );
                if ( at_point == 0.5 ) ++near;
            }
            EXPECT_GT( near, 20 );
            EXPECT_LT( near, 480 );
        }

        TEST( SizeField, GradationLimitsTheSizeAroundTheParts )
        {
            size_field f;
            f.global_size = 2;
            f.balls = { { { 0, 0, 0 }, 1, 0.1 } };
            f.boxes = { { { 10, 0, 0 }, { 11, 1, 1 }, 0.2 } };
            f.patches = { { { { { { 20, 0, 0 }, { 21, 0, 0 }, { 20, 1, 0 } } } }, {}, 0.5, 0.3 } };
            const point near_ball{ 0, 3, 0 }, near_box{ 11.3, 1.4, 0.5 }, near_patch{ 20.2, 0.2, 2.5 };
            EXPECT_EQ( evaluate_size( f, near_ball, 0 ), 2 ); // no gradation
            f.gradation = 0.5;
            EXPECT_TRUE( check_size_field( f ) );
            EXPECT_DOUBLE_EQ( evaluate_size( f, near_ball, 0 ), 0.1 + 0.5 * 2 );
            EXPECT_DOUBLE_EQ( evaluate_size( f, near_box, 0 ), 0.2 + 0.5 * 0.5 );
            EXPECT_NEAR( evaluate_size( f, near_patch, 0 ), 0.3 + 0.5 * 2, 1e-6 );
            EXPECT_DOUBLE_EQ( evaluate_size( f, { 0, 0.5, 0 }, 0 ), 0.1 );
            EXPECT_EQ( evaluate_size( f, { 0, 100, 0 }, 0 ), 2 );
            // A tetrahedron with this centroid.
            const corners t{ { { 0.1, 3, 0 }, { -0.1, 3.1, 0 }, { 0, 2.9, 0.1 }, { 0, 3, -0.1 } } };
            EXPECT_NEAR( sizing::size_evaluator( f ).of_tetrahedron( t, 0 ), 1.1, 1e-12 );
            for ( const double bad : { -0.1, inf, std::nan( "" ) } )
            {
                f.gradation = bad;
                const auto r = check_size_field( f );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            }
        }

        TEST( SizeField, PatchesOfASurface )
        {
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 0.2, 0.2, 0.2 ), b = m.add_vertex( 0.8, 0.2, 0.2 ),
                          c = m.add_vertex( 0.8, 0.8, 0.2 );
            m.add_segment( a, b );
            m.add_segment( b, c );
            surface_mesh_view input = m.view();
            EXPECT_EQ( surface_patch( input, 0, 0.1 )->triangles.size(), 12u ); // without ids, all are 0
            std::vector<std::int32_t> ids( 12, 3 );
            ids[ 5 ] = ids[ 7 ] = -4;
            input.surface_ids = ids;
            const auto surface_or = surface_patch( input, -4, 0.1, 0.25 );
            ASSERT_TRUE( surface_or );
            const size_field::patch& surface = *surface_or;
            ASSERT_EQ( surface.triangles.size(), 2u );
            EXPECT_TRUE( surface.segments.empty() );
            EXPECT_EQ( surface.size, 0.1 );
            EXPECT_EQ( surface.distance, 0.25 );
            for ( std::size_t i = 0; i < 3; ++i )
                for ( std::size_t k = 0; k < 3; ++k )
                    EXPECT_EQ( surface.triangles[ 1 ][ i ][ k ],
                               input.coordinates[ 3 * input.triangles[ 21 + i ] + k ] );
            const std::vector<index_t> second{ 1 };
            const auto segment_or = segment_patch( input, second, 0.1 );
            ASSERT_TRUE( segment_or );
            const size_field::patch& segment = *segment_or;
            ASSERT_EQ( segment.segments.size(), 1u );
            EXPECT_EQ( segment.segments[ 0 ], ( std::array<point, 2>{ { { 0.8, 0.2, 0.2 }, { 0.8, 0.8, 0.2 } } } ) );
            EXPECT_EQ( segment.distance, 0 );

            size_field f;
            f.patches = { surface, segment };
            EXPECT_TRUE( check_size_field( f ) );
            const auto expect_bad = [ & ]( const size_field::patch& bad )
            {
                size_field g;
                g.patches = { bad };
                const auto r = check_size_field( g );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            };
            expect_bad( { {}, {}, 0, 0.1 } );
            expect_bad( surface_patch( input, 3, 0 ).value() );
            expect_bad( surface_patch( input, 3, 0.1, -1 ).value() );
            size_field::patch nan = segment;
            nan.segments[ 0 ][ 1 ][ 2 ] = std::nan( "" );
            expect_bad( nan );

            const auto expect_invalid = []( const result<size_field::patch>& r )
            {
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            };
            const std::vector<index_t> none, beyond{ 1, 2 };
            expect_invalid( surface_patch( input, 99, 0.1 ) ); // no such surface
            expect_invalid( segment_patch( input, none, 0.1 ) );
            expect_invalid( segment_patch( input, beyond, 0.1 ) );
            surface_mesh_view broken = input;
            broken.surface_ids = std::span( ids ).first( 11 );
            expect_invalid( surface_patch( broken, 3, 0.1 ) );
            broken = input;
            broken.coordinates = input.coordinates.first( 3 * 7 );
            expect_invalid( surface_patch( broken, 3, 0.1 ) );
            expect_invalid( segment_patch( broken, second, 0.1 ) );
        }

        TEST( SizeField, AnalyzeSizeOnAGeneratedMesh )
        {
            auto gen = generate( test::box_mesh().view() ); // unit cube
            ASSERT_TRUE( gen );
            size_field f;
            f.global_size = 2.0;
            auto ok = analyze_size( gen.value().mesh, f );
            EXPECT_EQ( ok.oversized, 0u );
            EXPECT_LE( ok.max_ratio, std::sqrt( 3.0 ) / 2.0 + 1e-15 );
            f.global_size = 0.5;
            auto bad = analyze_size( gen.value().mesh, f );
            EXPECT_EQ( bad.oversized, bad.tetrahedra );
            EXPECT_EQ( bad.violating.size(), bad.tetrahedra );
            EXPECT_GE( bad.max_ratio, 2.0 );
            size_field small;
            small.global_size = 2.0;
            small.balls = { { { 0.8, 0.7, 0.9 }, 0.001, 0.01 } };
            const auto missed = analyze_size( gen.value().mesh, small );
            EXPECT_GE( missed.oversized, 1u );
            EXPECT_GE( missed.max_ratio, 100.0 );
            const size_field none;
            EXPECT_EQ( analyze_size( gen.value().mesh, none ).max_ratio, 0.0 );
        }
    } // namespace
} // namespace tetramesh
