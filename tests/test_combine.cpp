#include "meshes.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <tetramesh/combine.hpp>
#include <tetramesh/generate.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        std::map<std::int32_t, double> region_volumes( const tet_mesh& m )
        {
            std::map<std::int32_t, double> out;
            for ( std::size_t t = 0; t < m.tetrahedron_regions.size(); ++t )
            {
                std::array<geometry::point3d, 4> p;
                for ( std::size_t i = 0; i < 4; ++i )
                    p[ i ] = geometry::point_at( m.coordinates, m.tetrahedra[ 4 * t + i ] );
                const auto ab = geometry::sub( p[ 1 ], p[ 0 ] ), ac = geometry::sub( p[ 2 ], p[ 0 ] ),
                           ad = geometry::sub( p[ 3 ], p[ 0 ] );
                out[ m.tetrahedron_regions[ t ] ] += geometry::dot( ab, geometry::cross( ac, ad ) ) / 6;
            }
            return out;
        }

        // Of the mesh of the combined bodies.
        std::map<std::int32_t, double> volumes( const std::vector<body>& bodies, const combine_options& how = {} )
        {
            const auto c = combine_bodies( bodies, how );
            EXPECT_TRUE( c ) << ( c ? "" : c.error().message );
            if ( !c ) return {};
            EXPECT_TRUE( c->remaining.is_valid() ) << to_error( c->remaining ).message;
            EXPECT_EQ( c->triangle_bodies.size(), c->surface.triangles.size() / 3 );
            EXPECT_EQ( c->triangle_sources.size(), c->surface.triangles.size() / 3 );
            generate_options options;
            options.plc = true;
            options.region_seeds = c->region_seeds;
            const auto m = generate( c->surface.view(), options );
            EXPECT_TRUE( m ) << ( m ? "" : m.error().message );
            return m ? region_volumes( m->mesh ) : std::map<std::int32_t, double>{};
        }

        void expect_near( const std::map<std::int32_t, double>& a, const std::map<std::int32_t, double>& b,
                          double tolerance )
        {
            ASSERT_EQ( a.size(), b.size() );
            for ( auto x = a.begin(), y = b.begin(); x != a.end(); ++x, ++y )
            {
                EXPECT_EQ( x->first, y->first );
                EXPECT_NEAR( x->second, y->second, tolerance ) << "region " << x->first;
            }
        }

        test::mesh turned( test::mesh m, double turn, double tilt, const geometry::point3d& shift )
        {
            for ( std::size_t v = 0; v < m.coords.size(); v += 3 )
            {
                const double x = m.coords[ v ], y = m.coords[ v + 1 ], z = m.coords[ v + 2 ];
                const double u = x * std::cos( turn ) - y * std::sin( turn );
                const double w = x * std::sin( turn ) + y * std::cos( turn );
                m.coords[ v ] = u + shift[ 0 ];
                m.coords[ v + 1 ] = w * std::cos( tilt ) - z * std::sin( tilt ) + shift[ 1 ];
                m.coords[ v + 2 ] = w * std::sin( tilt ) + z * std::cos( tilt ) + shift[ 2 ];
            }
            return m;
        }
    } // namespace

    TEST( Combine, TheLastBodyCounts )
    {
        const auto outer = test::box_mesh( 0, 0, 0, 4, 4, 4 ), a = test::box_mesh( 1, 1, 1, 1, 1, 1 ),
                   b = test::box_mesh( 1.5, 1.25, 1.25, 1, 1, 1 );
        const double common = 0.5 * 0.75 * 0.75;
        expect_near( volumes( { { outer.view(), 1 }, { a.view(), 2 }, { b.view(), 3 } } ),
                     { { 1, 64 - 2 + common }, { 2, 1 - common }, { 3, 1 } }, 1e-12 );
        expect_near( volumes( { { outer.view(), 1 }, { b.view(), 3 }, { a.view(), 2 } } ),
                     { { 1, 64 - 2 + common }, { 2, 1 }, { 3, 1 - common } }, 1e-12 );
    }

    TEST( Combine, CutsOutBodiesWithoutARegion )
    {
        const auto outer = test::box_mesh( 0, 0, 0, 4, 4, 4 ), hole = test::box_mesh( 3, 1, 1, 2, 1, 1 ),
                   inside = test::box_mesh( 3.25, 1.25, 1.25, 0.5, 0.5, 0.5 );
        expect_near( volumes( { { outer.view(), 1 }, { hole.view(), std::nullopt }, { inside.view(), 2 } } ),
                     { { 1, 63 }, { 2, 0.125 } }, 1e-12 );
    }

    TEST( Combine, NoSurfaceInsideARegion )
    {
        // The second box covers the first one.
        const auto a = test::box_mesh( 1, 1, 1, 1, 1, 1 ), b = test::box_mesh( 0, 0, 0, 3, 3, 3 ),
                   c = test::box_mesh( 3, 0, 0, 3, 3, 3 );
        const std::vector<body> bodies{ { a.view(), 1 }, { b.view(), 2 }, { c.view(), 2 } };
        expect_near( volumes( bodies ), { { 2, 54 } }, 1e-12 );
        const auto r = combine_bodies( bodies );
        ASSERT_TRUE( r );
        EXPECT_EQ( r->surface.triangles.size() / 3, 20u ); // without the common side
    }

    TEST( Combine, NestedBodiesAndCavities )
    {
        std::vector<test::mesh> boxes;
        std::vector<body> bodies;
        for ( int i = 0; i < 5; ++i ) boxes.push_back( test::box_mesh( i, i, i, 10 - 2 * i, 10 - 2 * i, 10 - 2 * i ) );
        for ( int i = 0; i < 5; ++i ) bodies.push_back( { boxes[ static_cast<std::size_t>( i ) ].view(), i } );
        expect_near( volumes( bodies ), { { 0, 488 }, { 1, 296 }, { 2, 152 }, { 3, 56 }, { 4, 8 } }, 1e-10 );

        // In both orientations of the cavity.
        for ( const bool flip : { false, true } )
        {
            auto hollow = test::box_mesh( 0, 0, 0, 3, 3, 3 );
            hollow.append( test::box_mesh( 1, 1, 1 ), flip );
            const auto across = test::box_mesh( -1, 1.25, 1.25, 5, 0.5, 0.5 );
            expect_near( volumes( { { hollow.view(), 1 }, { across.view(), 2 } } ), { { 1, 25.5 }, { 2, 1.25 } },
                         1e-12 );
        }
    }

    TEST( Combine, SourcesAndSurfaceIds )
    {
        const auto a = test::box_mesh(), b = test::box_mesh( 0.5, 0.25, 0.25, 1, 0.5, 0.5 );
        const std::vector<std::int32_t> ids( 12, 7 );
        const std::vector<body> bodies{ { a.view(), 1 }, { { b.coords, b.tris, ids }, 2 } };
        const auto r = combine_bodies( bodies );
        ASSERT_TRUE( r );
        ASSERT_EQ( r->surface.surface_ids.size(), r->triangle_bodies.size() );
        for ( std::size_t t = 0; t < r->triangle_bodies.size(); ++t )
        {
            EXPECT_EQ( r->surface.surface_ids[ t ], r->triangle_bodies[ t ] == 1 ? 7 : 0 );
            // The part is in the plane of its triangle.
            const auto& from = r->triangle_bodies[ t ] == 1 ? b : a;
            const auto corner = [ & ]( std::size_t i )
            {
                return geometry::point_at( from.coords, from.tris[ 3 * r->triangle_sources[ t ] + i ] );
            };
            const auto n = geometry::triangle_normal( corner( 0 ), corner( 1 ), corner( 2 ) );
            for ( std::size_t i = 0; i < 3; ++i )
                EXPECT_NEAR( geometry::dot( n, geometry::sub( geometry::point_at( r->surface.coordinates,
                                                                                  r->surface.triangles[ 3 * t + i ] ),
                                                              corner( 0 ) ) ),
                             0, 1e-12 );
        }
    }

    // Boxes with their sides on a grid: many equal faces, edges and vertices. In a tilted grid,
    // these are equal only up to rounding.
    TEST( Combine, BoxesOnAGrid )
    {
        std::mt19937 random( 1 );
        for ( int i = 0; i < 600; ++i )
        {
            const int cells = i % 4 < 2 ? 4 : 8;
            const double scale = i % 2 == 0 ? 1.0 : 1.0 / 3;
            // Along the axes, tilted, and tilted with float coordinates.
            const int kind = i % 3;
            const double turn = kind == 0 ? 0 : 0.01 * static_cast<double>( random() % 600 ),
                         tilt = kind == 0 ? 0 : 0.01 * static_cast<double>( random() % 300 );
            std::vector<std::optional<std::int32_t>> cell( static_cast<std::size_t>( cells * cells * cells ) );
            std::vector<test::mesh> boxes;
            std::vector<std::optional<std::int32_t>> regions;
            for ( int b = 0; b < 2 + i % 5; ++b )
            {
                std::array<int, 3> lo{}, hi{};
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    lo[ k ] = static_cast<int>( random() % static_cast<unsigned>( cells ) );
                    hi[ k ] = lo[ k ] + 1 + static_cast<int>( random() % static_cast<unsigned>( cells - lo[ k ] ) );
                }
                auto box = test::box_mesh( lo[ 0 ] * scale, lo[ 1 ] * scale, lo[ 2 ] * scale,
                                           ( hi[ 0 ] - lo[ 0 ] ) * scale, ( hi[ 1 ] - lo[ 1 ] ) * scale,
                                           ( hi[ 2 ] - lo[ 2 ] ) * scale );
                if ( kind > 0 ) box = turned( std::move( box ), turn, tilt, { 0.3, 0, 0 } );
                if ( kind == 2 )
                    for ( double& x : box.coords ) x = static_cast<float>( x );
                boxes.push_back( std::move( box ) );
                const auto id = static_cast<std::int32_t>( random() % 5 );
                regions.push_back( id == 0 ? std::nullopt : std::optional( id ) );
                for ( int x = lo[ 0 ]; x < hi[ 0 ]; ++x )
                    for ( int y = lo[ 1 ]; y < hi[ 1 ]; ++y )
                        for ( int z = lo[ 2 ]; z < hi[ 2 ]; ++z )
                            cell[ static_cast<std::size_t>( ( x * cells + y ) * cells + z ) ] = regions.back();
            }
            std::map<std::int32_t, double> expected;
            for ( const auto& id : cell )
                if ( id ) expected[ *id ] += scale * scale * scale;
            if ( expected.empty() ) continue;
            std::vector<body> bodies;
            for ( std::size_t b = 0; b < boxes.size(); ++b ) bodies.push_back( { boxes[ b ].view(), regions[ b ] } );
            SCOPED_TRACE( i );
            combine_options how;
            if ( kind == 2 ) how.gap = 1e-5;
            expect_near( volumes( bodies, how ), expected, kind == 2 ? 1e-3 : 1e-9 );
        }
    }

    TEST( Combine, BodiesInAnyDirection )
    {
        const std::vector<test::mesh> shapes{ test::box_mesh( -0.5, -0.5, -0.5 ), test::uv_sphere_mesh( 9, 14, 0.7 ),
                                              test::star_prism_mesh( 5, 0.9, 0.4, 0.5 ),
                                              test::cylinder_mesh( 16, 0.5, 1.2 ) };
        std::mt19937 random( 5 );
        const auto between = [ & ]( double a, double b )
        {
            return a + ( b - a ) * static_cast<double>( random() ) * 0x1p-32;
        };
        const auto outer = test::box_mesh( -3, -3, -3, 6, 6, 6 );
        for ( int i = 0; i < 100; ++i )
        {
            std::vector<test::mesh> placed;
            for ( int b = 0; b < 2 + i % 3; ++b )
            {
                const auto& shape = shapes[ random() % shapes.size() ];
                const double turn = between( 0, 6.3 ), tilt = between( 0, 3.2 );
                const geometry::point3d shift{ between( -0.5, 0.5 ), between( -0.5, 0.5 ), between( -0.5, 0.5 ) };
                placed.push_back( turned( shape, turn, tilt, shift ) );
            }
            std::vector<body> bodies{ { outer.view(), 0 } };
            for ( std::size_t b = 0; b < placed.size(); ++b )
                bodies.push_back( { placed[ b ].view(), static_cast<std::int32_t>( b + 1 ) } );
            SCOPED_TRACE( i );
            const auto v = volumes( bodies );
            // The last body is whole, and nothing is lost.
            const auto alone = volumes( { bodies.back() } );
            ASSERT_EQ( alone.size(), 1u );
            const auto last = static_cast<std::int32_t>( placed.size() );
            ASSERT_TRUE( v.contains( last ) );
            EXPECT_NEAR( v.at( last ), alone.begin()->second, 1e-9 );
            double sum = 0;
            for ( const auto& [ id, x ] : v ) sum += x;
            EXPECT_NEAR( sum, 216, 1e-9 );
        }
    }

    TEST( Combine, RemovesShortEdges )
    {
        const auto a = test::uv_sphere_mesh( 12, 24 );
        const auto b = turned( test::cylinder_mesh( 24, 0.4, 3 ), 0.3, 0.7, { 0.1, 0.6, -0.9 } );
        const std::vector<body> bodies{ { a.view(), 1 }, { b.view(), 2 } };
        const auto shortest = []( const combine_result& r )
        {
            double out = 1;
            const auto& t = r.surface.triangles;
            for ( std::size_t i = 0; i < t.size(); ++i )
            {
                const index_t next = i % 3 == 2 ? t[ i - 2 ] : t[ i + 1 ];
                const auto a_point = geometry::point_at( r.surface.coordinates, t[ i ] ),
                           b_point = geometry::point_at( r.surface.coordinates, next );
                out = std::min( out, geometry::length( geometry::sub( a_point, b_point ) ) );
            }
            return out;
        };
        const auto exact = combine_bodies( bodies );
        combine_options how;
        how.tolerance = 0.02;
        const auto moved = combine_bodies( bodies, how );
        ASSERT_TRUE( exact && moved );
        ASSERT_TRUE( moved->remaining.is_valid() );
        EXPECT_LT( moved->surface.triangles.size(), exact->surface.triangles.size() );
        EXPECT_GT( shortest( *moved ), 3 * shortest( *exact ) );
        // The volumes change by less than the area times the tolerance.
        expect_near( volumes( bodies, how ), volumes( bodies ), 0.1 );
    }

    TEST( Combine, Errors )
    {
        EXPECT_EQ( combine_bodies( {} ).error().code, error_code::invalid_input );
        const auto good = test::box_mesh();
        auto open = good;
        open.tris.resize( open.tris.size() - 3 );
        const std::vector<body> with_open{ { good.view(), 1 }, { open.view(), 2 } };
        const auto r = combine_bodies( with_open );
        ASSERT_FALSE( r );
        EXPECT_EQ( r.error().code, error_code::invalid_input );
        EXPECT_NE( r.error().message.find( "body 1" ), std::string::npos );
        const std::vector<index_t> segment{ 0, 6 };
        const std::vector<body> with_segment{ { { good.coords, good.tris, {}, segment }, 1 } };
        EXPECT_EQ( combine_bodies( with_segment ).error().code, error_code::unsupported_geometry );
        for ( const double bad : { -1.0, std::numeric_limits<double>::quiet_NaN() } )
        {
            const std::vector<body> one{ { good.view(), 1 } };
            combine_options how;
            how.gap = bad;
            EXPECT_EQ( combine_bodies( one, how ).error().code, error_code::invalid_input );
            how = {};
            how.tolerance = bad;
            EXPECT_EQ( combine_bodies( one, how ).error().code, error_code::invalid_input );
        }
        const std::vector<body> nothing{ { good.view(), std::nullopt } };
        const auto empty = combine_bodies( nothing );
        ASSERT_TRUE( empty );
        EXPECT_FALSE( empty->remaining.is_valid() );
    }

    TEST( Combine, DoesNotDependOnTheThreads )
    {
        const auto a = test::uv_sphere_mesh( 20, 40 ), b = test::cylinder_mesh( 32, 0.5, 3 );
        const std::vector<body> bodies{ { a.view(), 1 }, { b.view(), 2 } };
        combine_options one, four;
        one.threads = 1;
        four.threads = 4;
        const auto x = combine_bodies( bodies, one ), y = combine_bodies( bodies, four );
        ASSERT_TRUE( x && y );
        EXPECT_EQ( x->surface.coordinates, y->surface.coordinates );
        EXPECT_EQ( x->surface.triangles, y->surface.triangles );
        ASSERT_EQ( x->region_seeds.size(), y->region_seeds.size() );
        for ( std::size_t i = 0; i < x->region_seeds.size(); ++i )
            EXPECT_EQ( x->region_seeds[ i ].point, y->region_seeds[ i ].point );
    }
} // namespace tetramesh
