#include "meshes.hpp"
#include "tetramesh/geometry/location.hpp"

#include <tetramesh/locate.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using point = std::array<double, 3>;

        // Much finer near one corner.
        tet_mesh graded_mesh( const test::mesh& input, const point& fine )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.function = [ fine ]( const point& p, std::int32_t )
            {
                const double d = std::hypot( p[ 0 ] - fine[ 0 ], p[ 1 ] - fine[ 1 ], p[ 2 ] - fine[ 2 ] );
                return 0.02 + 0.4 * d;
            };
            auto r = generate( input.view(), o );
            EXPECT_TRUE( r );
            EXPECT_GT( r->statistics.tetrahedra, 1000u );
            return std::move( r ).value().mesh;
        }

        point_locator locator_of( const tet_mesh& mesh )
        {
            auto r = build_point_locator( mesh );
            EXPECT_TRUE( r );
            return std::move( r ).value();
        }

        std::array<point, 4> corners( const tet_mesh& m, std::size_t t )
        {
            std::array<point, 4> p{};
            for ( std::size_t i = 0; i < 4; ++i )
                p[ i ] = geometry::point_at( m.coordinates, m.tetrahedra[ 4 * t + i ] );
            return p;
        }

        index_t by_trying_all( const tet_mesh& m, const point& p )
        {
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
            {
                const auto c = corners( m, t );
                if ( geometry::locate_in_tetrahedron( p, c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] ).inside )
                    return static_cast<index_t>( t );
            }
            return invalid_index;
        }

        void expect_weights_give_the_point( const tet_mesh& m, const point_location& at, const point& p )
        {
            const auto c = corners( m, at.tetrahedron );
            double sum = 0;
            point q{ 0, 0, 0 };
            for ( std::size_t i = 0; i < 4; ++i )
            {
                EXPECT_GE( at.weights[ i ], 0 );
                sum += at.weights[ i ];
                for ( std::size_t k = 0; k < 3; ++k ) q[ k ] += at.weights[ i ] * c[ i ][ k ];
            }
            EXPECT_NEAR( sum, 1, 1e-15 );
            for ( std::size_t k = 0; k < 3; ++k ) EXPECT_NEAR( q[ k ], p[ k ], 1e-10 );
        }
    } // namespace

    TEST( Locate, AgreesWithTryingAllTetrahedra )
    {
        const std::vector<std::pair<tet_mesh, double>> cases{
            { graded_mesh( test::hollow_box_mesh(), { 0, 0, 0 } ), 3.0 },
            { graded_mesh( test::uv_sphere_mesh( 6, 10 ), { 0, 0, 1 } ), 1.0 } };
        for ( const auto& [ mesh, size ] : cases )
        {
            const point_locator locator = locator_of( mesh );
            std::vector<point> points;
            std::mt19937 rng( 5 );
            const auto random = [ & ]
            {
                return static_cast<double>( rng() ) * 0x1p-32;
            };
            for ( int i = 0; i < 1500; ++i )
            {
                const double s = i % 2 == 0 ? 0.1 : size;
                points.push_back(
                    { s * ( 2.2 * random() - 1.1 ), s * ( 2.2 * random() - 1.1 ), s * ( 2.2 * random() - 1.1 ) } );
            }
            for ( std::size_t v = 0; v < mesh.coordinates.size() / 3; v += 7 )
                points.push_back( geometry::point_at( mesh.coordinates, static_cast<index_t>( v ) ) );
            std::size_t inside = 0;
            for ( const point& p : points )
            {
                const point_location at = locator.locate( p );
                ASSERT_EQ( at.tetrahedron, by_trying_all( mesh, p ) );
                if ( !at.is_inside() ) continue;
                ++inside;
                expect_weights_give_the_point( mesh, at, p );
            }
            EXPECT_GT( inside, points.size() / 10 );
            EXPECT_LT( inside, points.size() );
        }
    }

    TEST( Locate, LeavesNoGaps )
    {
        const point_locator locator = locator_of( graded_mesh( test::box_mesh(), { 0, 0, 0 } ) );
        constexpr int n = 24;
        for ( int x = 0; x <= n; ++x )
            for ( int y = 0; y <= n; ++y )
                for ( int z = 0; z <= n; ++z )
                    ASSERT_TRUE( locator.locate( { double( x ) / n, double( y ) / n, double( z ) / n } ).is_inside() );
        const double above = std::nextafter( 1.0, 2.0 );
        EXPECT_FALSE( locator.locate( { above, 0.5, 0.5 } ).is_inside() );
        EXPECT_FALSE( locator.locate( { 0.5, 0.5, -1e-20 } ).is_inside() );
    }

    TEST( Locate, WeightsAreExactlyZeroOffTheFace )
    {
        tet_mesh mesh;
        mesh.coordinates = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1 };
        mesh.tetrahedra = { 0, 2, 1, 4, 0, 1, 2, 3 };
        const point_locator locator = locator_of( mesh );
        const auto on_face = locator.locate( { 0.25, 0.5, 0 } );
        EXPECT_EQ( on_face.tetrahedron, 0u );
        EXPECT_EQ( on_face.weights, ( std::array<double, 4>{ 0.25, 0.5, 0.25, 0 } ) );
        const auto on_vertex = locator.locate( { 0, 0, 1 } );
        EXPECT_EQ( on_vertex.tetrahedron, 1u );
        EXPECT_EQ( on_vertex.weights, ( std::array<double, 4>{ 0, 0, 0, 1 } ) );
        // Taken as 0.
        EXPECT_EQ( locator.locate( { 0, 0, 1e-40 } ).tetrahedron, 0u );
    }

    TEST( Locate, WeightsAreExactlyZeroInSpiteOfRounding )
    {
        // The first three vertices and the points are in the plane z = x + y, exactly.
        const auto in_plane = []( double x, double y )
        {
            const auto rounded = []( double c )
            {
                return std::round( c * 0x1p26 ) * 0x1p-26;
            };
            return point{ rounded( x ), rounded( y ), rounded( x ) + rounded( y ) };
        };
        tet_mesh mesh;
        for ( const point& p :
              { in_plane( 0.1, 0.2 ), in_plane( 1.3, 0.3 ), in_plane( 0.7, 1.7 ), point{ 0.2, 0.9, 5 } } )
            mesh.coordinates.insert( mesh.coordinates.end(), p.begin(), p.end() );
        mesh.tetrahedra = { 0, 1, 2, 3 };
        const point_locator locator = locator_of( mesh );
        for ( int i = 0; i < 50; ++i )
        {
            const point p = in_plane( 0.6 + 0.0037 * i, 0.7 );
            const auto at = locator.locate( p );
            ASSERT_TRUE( at.is_inside() );
            EXPECT_EQ( at.weights[ 3 ], 0 );
            expect_weights_give_the_point( mesh, at, p );
        }
    }

    TEST( Locate, PointsOutsideHaveNoTetrahedron )
    {
        const double inf = std::numeric_limits<double>::infinity();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const point_locator locator = locator_of( graded_mesh( test::hollow_box_mesh(), { 0, 0, 0 } ) );
        for ( const point& p :
              std::vector<point>{ { 1.5, 1.5, 1.5 }, { 4, 1, 1 }, { 1e300, 0, 0 }, { inf, 0, 0 }, { nan, 0.5, 0.5 } } )
        {
            const auto at = locator.locate( p );
            EXPECT_FALSE( at.is_inside() );
            EXPECT_EQ( at.weights, ( std::array<double, 4>{} ) );
        }
        EXPECT_FALSE( locator_of( {} ).locate( { 0, 0, 0 } ).is_inside() );
    }

    TEST( Locate, ManyPointsAtOnce )
    {
        std::optional<point_locator> locator;
        {
            const tet_mesh mesh = graded_mesh( test::box_mesh(), { 1, 1, 1 } );
            locator = locator_of( mesh );
        } // the locator does not need the mesh
        std::vector<double> points;
        for ( int i = 0; i < 5000; ++i )
            for ( const double step : { 0.137, 0.271, 0.419 } ) points.push_back( std::fmod( i * step, 1.1 ) );
        const auto one = locator->locate_all( points, 1 );
        const auto four = locator->locate_all( points, 4 );
        ASSERT_EQ( one.size(), 5000u );
        ASSERT_EQ( four.size(), 5000u );
        for ( std::size_t i = 0; i < one.size(); ++i )
        {
            const auto at = locator->locate( { points[ 3 * i ], points[ 3 * i + 1 ], points[ 3 * i + 2 ] } );
            for ( const auto& other : { one[ i ], four[ i ] } )
            {
                ASSERT_EQ( other.tetrahedron, at.tetrahedron );
                ASSERT_EQ( other.weights, at.weights );
            }
        }
    }

    TEST( Locate, ChecksTheMesh )
    {
        tet_mesh mesh;
        mesh.coordinates = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        mesh.tetrahedra = { 0, 1, 2, 4 };
        const auto bad_vertex = build_point_locator( mesh );
        ASSERT_FALSE( bad_vertex );
        EXPECT_EQ( bad_vertex.error().code, error_code::invalid_input );

        // An inverted and a flat tetrahedron are left out.
        mesh.tetrahedra = { 0, 2, 1, 3, 0, 1, 2, 2, 0, 1, 2, 3 };
        EXPECT_EQ( locator_of( mesh ).locate( { 0.1, 0.1, 0.1 } ).tetrahedron, 2u );

        mesh.coordinates[ 3 ] = std::numeric_limits<double>::quiet_NaN();
        const auto bad_coordinate = build_point_locator( mesh );
        ASSERT_FALSE( bad_coordinate );
        EXPECT_EQ( bad_coordinate.error().code, error_code::numerical_failure );
    }
} // namespace tetramesh
