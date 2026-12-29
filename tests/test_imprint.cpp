#include "meshes.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/union_find.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>
#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <random>
#include <set>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using point = std::array<double, 3>;

        double area_of( std::span<const double> coordinates, std::span<const index_t> triangles, std::size_t t )
        {
            const point a = geometry::point_at( coordinates, triangles[ 3 * t ] );
            const point ab = geometry::sub( geometry::point_at( coordinates, triangles[ 3 * t + 1 ] ), a );
            const point ac = geometry::sub( geometry::point_at( coordinates, triangles[ 3 * t + 2 ] ), a );
            return 0.5 * geometry::length( geometry::cross( ab, ac ) );
        }

        double area_with_id( const surface_mesh& m, std::int32_t id )
        {
            double sum = 0;
            for ( std::size_t t = 0; t < m.surface_ids.size(); ++t )
                if ( m.surface_ids[ t ] == id ) sum += area_of( m.coordinates, m.triangles, t );
            return sum;
        }

        double total_area( const surface_mesh_view& m )
        {
            double sum = 0;
            for ( std::size_t t = 0; t < m.triangles.size() / 3; ++t ) sum += area_of( m.coordinates, m.triangles, t );
            return sum;
        }

        // The area of the surface in the volume, by clipping each triangle.
        double clipped_area( const surface_mesh_view& m, const convex_volume& volume )
        {
            double sum = 0;
            for ( std::size_t t = 0; t < m.triangles.size() / 3; ++t )
            {
                std::vector<point> polygon;
                for ( std::size_t i = 0; i < 3; ++i )
                    polygon.push_back( geometry::point_at( m.coordinates, m.triangles[ 3 * t + i ] ) );
                for ( const auto& side : volume.sides )
                {
                    std::vector<point> kept;
                    for ( std::size_t i = 0; i < polygon.size(); ++i )
                    {
                        const point &p = polygon[ i ], &q = polygon[ ( i + 1 ) % polygon.size() ];
                        const double hp = geometry::dot( side.normal, p ) - side.offset;
                        const double hq = geometry::dot( side.normal, q ) - side.offset;
                        if ( hp <= 0 ) kept.push_back( p );
                        if ( hp * hq < 0 )
                            kept.push_back(
                                geometry::add( p, geometry::scale( geometry::sub( q, p ), hp / ( hp - hq ) ) ) );
                    }
                    polygon = kept;
                }
                point twice{ 0, 0, 0 };
                for ( std::size_t i = 1; i + 1 < polygon.size(); ++i )
                    twice = geometry::add( twice, geometry::cross( geometry::sub( polygon[ i ], polygon[ 0 ] ),
                                                                   geometry::sub( polygon[ i + 1 ], polygon[ 0 ] ) ) );
                sum += 0.5 * geometry::length( twice );
            }
            return sum;
        }

        // The parts of each input triangle are in its plane up to rounding, and have its orientation.
        void expect_parts_of_the_input( const surface_mesh_view& input, const imprint_result& r )
        {
            const surface_mesh& m = r.surface;
            ASSERT_EQ( r.triangle_sources.size(), m.triangles.size() / 3 );
            ASSERT_EQ( m.surface_ids.size(), m.triangles.size() / 3 );
            ASSERT_GE( m.coordinates.size(), input.coordinates.size() );
            for ( std::size_t i = 0; i < input.coordinates.size(); ++i )
                ASSERT_EQ( m.coordinates[ i ], input.coordinates[ i ] );
            std::vector<double> areas( input.triangles.size() / 3 );
            for ( std::size_t t = 0; t < r.triangle_sources.size(); ++t )
            {
                const std::size_t source = r.triangle_sources[ t ];
                areas[ source ] += area_of( m.coordinates, m.triangles, t );
                std::array<point, 3> of_source, part;
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    of_source[ i ] = geometry::point_at( m.coordinates, input.triangles[ 3 * source + i ] );
                    part[ i ] = geometry::point_at( m.coordinates, m.triangles[ 3 * t + i ] );
                }
                const auto normal = []( const std::array<point, 3>& p )
                {
                    return geometry::cross( geometry::sub( p[ 1 ], p[ 0 ] ), geometry::sub( p[ 2 ], p[ 0 ] ) );
                };
                ASSERT_GT( geometry::dot( normal( of_source ), normal( part ) ), 0 );
                const point n = normal( of_source );
                for ( const point& p : part )
                    ASSERT_NEAR( geometry::dot( n, geometry::sub( p, of_source[ 0 ] ) ), 0,
                                 1e-15 * geometry::length( n ) );
            }
            for ( std::size_t t = 0; t < areas.size(); ++t )
                ASSERT_NEAR( areas[ t ], area_of( input.coordinates, input.triangles, t ), 1e-6 );
        }

        void expect_valid( const surface_mesh& m, bool plc = false )
        {
            validation_options o;
            o.plc = plc;
            const auto report = validate_surface( m.view(), o );
            ASSERT_TRUE( report );
            EXPECT_TRUE( report->is_valid() )
                << ( report->issues.empty() ? "" : to_string( report->issues[ 0 ].kind ) );
        }

        imprint_result imprint_ok( const surface_mesh_view& input, const std::vector<imprint_area>& areas )
        {
            auto r = imprint( input, areas );
            EXPECT_TRUE( r ) << ( r ? "" : r.error().message );
            return std::move( r ).value();
        }

        // Of the part of the surface with the id: 1 for a disc, 0 for a ring.
        int euler_number( const surface_mesh& m, std::int32_t id )
        {
            std::set<index_t> vertices;
            std::set<std::pair<index_t, index_t>> edges;
            int triangles = 0;
            for ( std::size_t t = 0; t < m.surface_ids.size(); ++t )
            {
                if ( m.surface_ids[ t ] != id ) continue;
                ++triangles;
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const index_t a = m.triangles[ 3 * t + i ], b = m.triangles[ 3 * t + ( i + 1 ) % 3 ];
                    vertices.insert( a );
                    edges.insert( std::minmax( a, b ) );
                }
            }
            return static_cast<int>( vertices.size() ) - static_cast<int>( edges.size() ) + triangles;
        }

        // Connected by edges.
        std::size_t part_count( const surface_mesh& m, std::int32_t id )
        {
            support::union_find sets( m.surface_ids.size() );
            std::map<std::pair<index_t, index_t>, std::size_t> first;
            std::set<std::size_t> parts;
            for ( std::size_t t = 0; t < m.surface_ids.size(); ++t )
                for ( std::size_t i = 0; i < 3 && m.surface_ids[ t ] == id; ++i )
                {
                    const index_t a = m.triangles[ 3 * t + i ], b = m.triangles[ 3 * t + ( i + 1 ) % 3 ];
                    sets.unite( t, first.try_emplace( std::minmax( a, b ), t ).first->second );
                }
            for ( std::size_t t = 0; t < m.surface_ids.size(); ++t )
                if ( m.surface_ids[ t ] == id ) parts.insert( sets.find( t ) );
            return parts.size();
        }

        bool contains( const convex_volume& v, const point& p )
        {
            return std::all_of( v.sides.begin(), v.sides.end(),
                                [ & ]( const convex_volume::side& s )
                                {
                                    return geometry::dot( s.normal, p ) <= s.offset;
                                } );
        }

        // The area of a regular polygon with n corners on a circle.
        double polygon_area( int n, double r )
        {
            return 0.5 * n * r * r * std::sin( 2 * std::numbers::pi / n );
        }
    } // namespace

    TEST( Imprint, DiscOnAFlatFace )
    {
        const auto box = test::box_mesh();
        const std::vector<imprint_area> areas{
            { { *cylinder_volume( { 0.45, 0.55, 1 }, { 0, 0, 2 }, 0.1, 0.05 ) }, 7 } };
        const auto r = imprint_ok( box.view(), areas );
        expect_parts_of_the_input( box.view(), r );
        expect_valid( r.surface );
        EXPECT_NEAR( area_with_id( r.surface, 7 ), polygon_area( 32, 0.1 ), 1e-7 );
        EXPECT_NEAR( area_with_id( r.surface, 0 ), 6 - polygon_area( 32, 0.1 ), 1e-7 );
        // Only the corners, and where the diagonal of the face crosses the outline.
        EXPECT_LE( r.surface.coordinates.size() / 3, 8u + 32 + 4 );

        // The parts of the face are merged again for the mesh, except along the outline.
        generate_options o;
        o.merge_coplanar_facets = true;
        o.refinement.emplace();
        o.optimization.emplace();
        o.refinement->size.global_size = 0.3;
        o.refinement->size.patches = { *surface_patch( r.surface.view(), 7, 0.05 ) };
        const auto g = generate( r.surface.view(), o );
        ASSERT_TRUE( g ) << g.error().message;
        const auto unmet = report_unmet( g->mesh, o, g->statistics.refinement );
        EXPECT_EQ( unmet.size_violations + unmet.radius_edge_violations, 0u );
        double area = 0;
        for ( std::size_t t = 0; t < g->mesh.boundary_triangle_surface_ids.size(); ++t )
            if ( g->mesh.boundary_triangle_surface_ids[ t ] == 7 )
                area += area_of( g->mesh.coordinates, g->mesh.boundary_triangles, t );
        EXPECT_NEAR( area, polygon_area( 32, 0.1 ), 1e-7 );
    }

    TEST( Imprint, TiltedFlatFacesStayFlat )
    {
        // The caps consist of triangles that share a plane only up to rounding.
        test::mesh m = test::cylinder_mesh( 24, 1, 0.5 );
        const double c = std::cos( 0.5 ), s = std::sin( 0.5 );
        const auto tilt = [ & ]( const point& p )
        {
            return point{ c * p[ 0 ] - s * p[ 2 ], p[ 1 ], s * p[ 0 ] + c * p[ 2 ] };
        };
        for ( std::size_t v = 0; v < m.coords.size() / 3; ++v )
            std::ranges::copy( tilt( geometry::point_at( m.coords, v ) ),
                               m.coords.begin() + static_cast<std::ptrdiff_t>( 3 * v ) );
        const auto disc = cylinder_volume( tilt( { 0.3, 0.2, 0.5 } ), tilt( { 0, 0, 1 } ), 0.3, 0.1 );
        ASSERT_TRUE( disc );
        const auto r = imprint( m.view(), std::vector<imprint_area>{ { { *disc }, 1 } } );
        ASSERT_TRUE( r ) << r.error().message;
        generate_options o;
        o.refinement.emplace();
        o.optimization.emplace();
        const auto g = generate( r->surface.view(), o );
        ASSERT_TRUE( g ) << g.error().message;
        EXPECT_FALSE( g->statistics.exact_fallback );
        // The sides, the caps, and the disc.
        const std::set<index_t> groups( g->mesh.input_triangle_groups.begin(), g->mesh.input_triangle_groups.end() );
        EXPECT_EQ( groups.size(), 24u + 2 + 1 );
        quality_targets targets;
        targets.min_dihedral_deg = 10;
        EXPECT_EQ( analyze( g->mesh, targets ).min_dihedral_violations, 0u );
    }

    TEST( Imprint, OnlyTheNearSide )
    {
        const auto box = test::box_mesh();
        const auto side = prism_volume(
            std::vector<point>{ { 0.2, 0.2, 1 }, { 0.6, 0.2, 1 }, { 0.6, 0.5, 1 }, { 0.2, 0.5, 1 } }, 0.5 );
        const auto through =
            prism_volume( std::vector<point>{ { 0.2, 0.2, 1 }, { 0.2, 0.5, 1 }, { 0.6, 0.5, 1 }, { 0.6, 0.2, 1 } }, 2 );
        ASSERT_TRUE( side && through );
        EXPECT_NEAR( area_with_id( imprint_ok( box.view(), { { { *side }, 1 } } ).surface, 1 ), 0.12, 1e-7 );
        EXPECT_NEAR( area_with_id( imprint_ok( box.view(), { { { *through }, 1 } } ).surface, 1 ), 0.24, 1e-7 );
    }

    TEST( Imprint, AcrossEdgesAndAroundTheSurface )
    {
        const auto box = test::box_mesh();
        // 0.3 x 0.4 on each of the two sides at the edge x = z = 1.
        const auto corner = imprint_ok( box.view(), { { { *box_volume( { 0.7, 0.3, 0.7 }, { 2, 0.7, 2 } ) }, 1 } } );
        expect_parts_of_the_input( box.view(), corner );
        expect_valid( corner.surface );
        EXPECT_NEAR( area_with_id( corner.surface, 1 ), 0.24, 1e-7 );
        // A volume without bounds across.
        const auto cylinder = test::cylinder_mesh( 24, 1, 2 );
        const convex_volume layer{ { { { 0, 0, 5 }, 5 * 1.25 }, { { 0, 0, -1 }, -0.5 } } };
        const auto belt = imprint_ok( cylinder.view(), { { { layer }, 1 } } );
        expect_valid( belt.surface );
        EXPECT_NEAR( area_with_id( belt.surface, 1 ), 0.75 * 48 * std::sin( std::numbers::pi / 24 ), 1e-6 );
    }

    TEST( Imprint, SidesInFacesOfTheSurface )
    {
        // Only existing edges are needed: exactly one side of the box.
        const auto box = test::box_mesh();
        const auto r = imprint_ok( box.view(), { { { *box_volume( { 0, 0, 1 }, { 1, 1, 2 } ) }, 1 } } );
        EXPECT_EQ( r.surface.triangles.size(), box.tris.size() );
        EXPECT_NEAR( area_with_id( r.surface, 1 ), 1, 1e-12 );
    }

    TEST( Imprint, RandomVolumes )
    {
        std::mt19937 rng( 17 );
        const auto random = [ & ]( double low, double high )
        {
            return low + ( high - low ) * static_cast<double>( rng() ) * 0x1p-32;
        };
        const auto random_point = [ & ]( double r )
        {
            return point{ random( -r, r ), random( -r, r ), random( -r, r ) };
        };
        const std::vector<test::mesh> surfaces{ test::box_mesh( -1, -1, -1, 2, 2, 2 ), test::uv_sphere_mesh( 9, 14 ),
                                                test::star_prism_mesh( 5 ), test::uv_sphere_mesh( 30, 50 ) };
        int marked = 0;
        for ( int i = 0; i < 200; ++i )
        {
            const auto surface = surfaces[ static_cast<std::size_t>( i ) % surfaces.size() ].view();
            const auto corners = static_cast<std::size_t>( 3 + rng() % 20 );
            const auto volume = cylinder_volume( random_point( 1.1 ), random_point( 1 ), random( 0.01, 0.8 ),
                                                 random( 0.01, 1 ), corners );
            ASSERT_TRUE( volume );
            const double expected = clipped_area( surface, *volume );
            const auto r = imprint( surface, std::vector<imprint_area>{ { { *volume }, 1 } } );
            if ( !r )
            {
                EXPECT_LT( expected, 1e-6 ) << i;
                continue;
            }
            ++marked;
            if ( const auto snapped = imprint( surface, std::vector<imprint_area>{ { { *volume }, 1 } }, { 0.03 } ) )
            {
                ASSERT_NO_FATAL_FAILURE( expect_parts_of_the_input( surface, *snapped ) ) << i;
                ASSERT_NO_FATAL_FAILURE( expect_valid( snapped->surface ) ) << i;
            }
            ASSERT_NEAR( area_with_id( r->surface, 1 ), expected, 1e-6 ) << i;
            ASSERT_NO_FATAL_FAILURE( expect_parts_of_the_input( surface, *r ) ) << i;
            ASSERT_NO_FATAL_FAILURE( expect_valid( r->surface ) ) << i;
        }
        EXPECT_GT( marked, 100 );
    }

    TEST( Imprint, ToleranceAvoidsShortEdges )
    {
        const auto shortest_edge = []( const surface_mesh& m )
        {
            double shortest = std::numeric_limits<double>::infinity();
            for ( std::size_t t = 0; t < m.triangles.size(); t += 3 )
                for ( std::size_t i = 0; i < 3; ++i )
                    shortest = std::min(
                        shortest, geometry::length( geometry::sub(
                                      geometry::point_at( m.coordinates, m.triangles[ t + i ] ),
                                      geometry::point_at( m.coordinates, m.triangles[ t + ( i + 1 ) % 3 ] ) ) ) );
            return shortest;
        };
        const auto sphere = test::uv_sphere_mesh( 20, 40 );
        // The sides pass vertices at a distance of 0.001.
        const point v = geometry::point_at( sphere.coords, 7 * 40 + 6 );
        const std::vector<imprint_area> areas{
            { { *box_volume( { v[ 0 ] - 0.3, v[ 1 ] - 0.3, v[ 2 ] - 0.3 }, { v[ 0 ] + 0.001, v[ 1 ] + 0.001, 2 } ) },
              1 } };
        const auto exact = imprint( sphere.view(), areas );
        const auto snapped = imprint( sphere.view(), areas, { 0.02 } );
        ASSERT_TRUE( exact && snapped );
        expect_valid( snapped->surface );
        expect_parts_of_the_input( sphere.view(), *snapped );
        EXPECT_LT( shortest_edge( exact->surface ), 0.002 );
        EXPECT_GT( shortest_edge( snapped->surface ), 0.01 );
        // The outline has a length of about 1.2.
        EXPECT_NEAR( area_with_id( snapped->surface, 1 ), area_with_id( exact->surface, 1 ), 0.02 * 1.2 );
        EXPECT_FALSE( imprint( sphere.view(), areas, { -1 } ) );
        EXPECT_FALSE( imprint( sphere.view(), areas, { std::numeric_limits<double>::quiet_NaN() } ) );
    }

    TEST( Imprint, ToleranceAvoidsSmallAngles )
    {
        // The discs pass the vertical edges of the wall closely. Their sides are 0.039 long.
        const auto wall = test::cylinder_mesh( 96, 1, 1.2 );
        std::vector<imprint_area> areas;
        for ( int i = 0; i < 8; ++i )
        {
            const double angle = 2 * std::numbers::pi * ( i + 0.5 ) / 8;
            const double x = std::cos( angle ), y = std::sin( angle );
            areas.push_back( { { *cylinder_volume( { x, y, 0.6 }, { x, y, 0 }, 0.2, 0.2 ) }, i + 1 } );
        }
        const auto marked = imprint( wall.view(), areas, { 0.01 } );
        ASSERT_TRUE( marked );
        expect_valid( marked->surface );
        expect_parts_of_the_input( wall.view(), *marked );
        generate_options o;
        o.merge_coplanar_facets = true;
        o.refinement.emplace();
        o.optimization.emplace();
        o.refinement->size.global_size = 0.25;
        o.refinement->size.gradation = 0.4;
        for ( int i = 0; i < 8; ++i )
            o.refinement->size.patches.push_back( *surface_patch( marked->surface.view(), i + 1, 0.055 ) );
        const auto r = generate( marked->surface.view(), o );
        ASSERT_TRUE( r );
        EXPECT_GT( analyze( r->mesh ).min_dihedral_deg.min, 10 );
    }

    TEST( Imprint, ToleranceClosesGapsBetweenAreas )
    {
        const auto box = test::box_mesh( 0, 0, 0, 1, 1, 1 );
        const std::vector<imprint_area> areas{ { { *box_volume( { 0.2, 0.2, 0.9 }, { 0.5, 0.8, 1.1 } ) }, 1 },
                                               { { *box_volume( { 0.505, 0.3, 0.9 }, { 0.8, 0.7, 1.1 } ) }, 2 } };
        const auto r = imprint( box.view(), areas, { 0.02 } );
        ASSERT_TRUE( r );
        expect_valid( r->surface );
        EXPECT_NEAR( area_with_id( r->surface, 1 ), 0.3 * 0.6, 1e-6 );
        EXPECT_NEAR( area_with_id( r->surface, 2 ), 0.3 * 0.4, 1e-6 ); // from x = 0.5
    }

    // In a band around the wall and in a ring on a sphere, in one area or each in its own.
    TEST( Imprint, ToleranceLeavesNoGapsAtSharedSides )
    {
        const auto expect_same_topology = []( const test::mesh& m, const imprint_area& area, double tolerance )
        {
            std::vector<imprint_area> separate;
            for ( const convex_volume& volume : area.volumes )
                separate.push_back( { { volume }, static_cast<std::int32_t>( separate.size() + 1 ) } );
            for ( const std::vector<imprint_area>& areas : { std::vector{ area }, separate } )
            {
                auto exact = imprint( m.view(), areas ), moved = imprint( m.view(), areas, { tolerance } );
                ASSERT_TRUE( exact && moved );
                expect_valid( moved->surface );
                expect_parts_of_the_input( m.view(), *moved );
                for ( surface_mesh* s : { &exact->surface, &moved->surface } )
                    for ( std::int32_t& id : s->surface_ids ) id = id == 0 ? 0 : 1;
                EXPECT_EQ( euler_number( moved->surface, 1 ), euler_number( exact->surface, 1 ) );
                EXPECT_EQ( part_count( moved->surface, 1 ), 1u );
                EXPECT_EQ( part_count( exact->surface, 1 ), 1u );
            }
        };
        const auto wall = test::cylinder_mesh( 16, 1, 4 );
        for ( int k = 0; k < 40; ++k )
        {
            const double first = 0.1 * k, step = 0.2 + 0.005 * k;
            // The half-plane from the axis at the angle bounds the volumes on both sides.
            const auto after = []( double angle )
            {
                return point{ std::sin( angle ), -std::cos( angle ), 0 };
            };
            imprint_area band{ {}, 1 };
            for ( int i = 0; i < 4; ++i )
            {
                const double begin = first + step * i, middle = begin + step / 2;
                const point outward{ std::cos( middle ), std::sin( middle ), 0 };
                const point up{ 0.3 * std::sin( middle ), -0.3 * std::cos( middle ), 1 };
                const double height = 2 + 0.3 * step * i;
                band.volumes.push_back( { { { after( begin ), 0 },
                                            { geometry::scale( after( begin + step ), -1 ), 0 },
                                            { geometry::scale( outward, -1 ), 0 },
                                            { up, height + 0.1 },
                                            { geometry::scale( up, -1 ), 0.1 - height } } } );
            }
            expect_same_topology( wall, band, 0.03 );
        }
        const auto sphere = test::uv_sphere_mesh( 12, 24 );
        for ( int corners = 5; corners < 12; ++corners )
        {
            const auto at = [ & ]( int i, double radius )
            {
                const double angle = 2 * std::numbers::pi * ( i % corners ) / corners;
                return point{ 1, radius * std::cos( angle ), radius * std::sin( angle ) };
            };
            imprint_area ring{ {}, 1 };
            for ( int i = 0; i < corners; ++i )
            {
                const std::array side{ at( i, 0.2 ), at( i, 0.4 ), at( i + 1, 0.4 ), at( i + 1, 0.2 ) };
                ring.volumes.push_back( *prism_volume( side, 0.3 ) );
            }
            expect_same_topology( sphere, ring, 0.02 );
        }
    }

    TEST( Imprint, ToleranceDoesNotCutAnAreaAtAVertex )
    {
        // Squares of about four tolerances, some with a vertex of the sphere near a corner.
        const auto sphere = test::uv_sphere_mesh( 12, 24 );
        for ( int k = 0; k < 1000; ++k )
        {
            const double angle = 0.0137 * k, z = 0.0007 * k, radius = std::sqrt( 1 - z * z );
            const point center{ radius * std::cos( angle ), radius * std::sin( angle ), z };
            const std::vector<imprint_area> areas{ { { *cylinder_volume( center, center, 0.14, 0.2, 4 ) }, 1 } };
            const auto moved = imprint( sphere.view(), areas, { 0.05 } );
            ASSERT_TRUE( moved );
            EXPECT_EQ( part_count( moved->surface, 1 ), 1u ) << k;
            EXPECT_EQ( euler_number( moved->surface, 1 ), 1 ) << k;
        }
    }

    TEST( Imprint, PartsOfATriangleAreDelaunay )
    {
        // The thin area needs edges that are not Delaunay.
        const auto box = test::box_mesh();
        const auto r = imprint_ok( box.view(), { { { *cylinder_volume( { 0.5, 0.4, 1 }, { 0, 0, 1 }, 0.2, 0.3 ) }, 1 },
                                                 { { *box_volume( { 0.05, 0.65, 0.9 }, { 0.95, 0.66, 1.1 } ) }, 2 } } );
        const auto& m = r.surface;
        const std::size_t count = m.surface_ids.size();
        std::size_t pairs = 0;
        for ( std::size_t t = 0; t < count; ++t )
            for ( std::size_t u = 0; u < t; ++u )
            {
                if ( r.triangle_sources[ t ] != r.triangle_sources[ u ] || m.surface_ids[ t ] != m.surface_ids[ u ] )
                    continue;
                // The angles opposite a common edge.
                double sum = 0;
                int common = 0;
                for ( const auto& [ x, y ] : { std::pair( t, u ), std::pair( u, t ) } )
                    for ( std::size_t i = 0; i < 3; ++i )
                    {
                        const auto corner = [ & ]( std::size_t k )
                        {
                            return m.triangles[ 3 * x + ( i + k ) % 3 ];
                        };
                        const auto other = std::span( m.triangles ).subspan( 3 * y, 3 );
                        if ( std::find( other.begin(), other.end(), corner( 0 ) ) != other.end() )
                        {
                            ++common;
                            continue;
                        }
                        const point apex = geometry::point_at( m.coordinates, corner( 0 ) );
                        const point p = geometry::sub( geometry::point_at( m.coordinates, corner( 1 ) ), apex );
                        const point q = geometry::sub( geometry::point_at( m.coordinates, corner( 2 ) ), apex );
                        sum += std::atan2( geometry::length( geometry::cross( p, q ) ), geometry::dot( p, q ) );
                    }
                if ( common != 4 ) continue;
                ++pairs;
                EXPECT_LE( sum, std::numbers::pi + 1e-6 );
            }
        EXPECT_GT( pairs, 30u );
    }

    TEST( Imprint, SeveralAreasAndVolumes )
    {
        const auto box = test::box_mesh();
        const auto on_top = []( double x0, double y0, double x1, double y1 )
        {
            return *box_volume( { x0, y0, 0.9 }, { x1, y1, 1.1 } );
        };
        // An L of two overlapping boxes, and a later area on a part of it.
        const auto r = imprint_ok( box.view(), { { { on_top( 0.1, 0.1, 0.7, 0.3 ), on_top( 0.1, 0.1, 0.3, 0.8 ) }, 1 },
                                                 { { on_top( 0.2, 0.2, 0.5, 0.5 ) }, 2 } } );
        expect_parts_of_the_input( box.view(), r );
        expect_valid( r.surface );
        EXPECT_NEAR( area_with_id( r.surface, 2 ), 0.09, 1e-7 );
        EXPECT_NEAR( area_with_id( r.surface, 1 ), 0.12 + 0.14 - 0.04 - ( 0.03 + 0.03 - 0.01 ), 1e-7 );
        EXPECT_NEAR( total_area( r.surface.view() ), 6, 1e-7 );
        // A later area next to a thin one must not change its outline.
        const auto thin =
            imprint_ok( box.view(), { { { on_top( 0.1, 0.1, 0.9, 0.11 ) }, 1 },
                                      { { on_top( 0.4, 0.15, 0.5, 0.2 ), on_top( 0.6, 0.02, 0.61, 0.09 ) }, 2 } } );
        expect_valid( thin.surface );
        EXPECT_NEAR( area_with_id( thin.surface, 1 ), 0.008, 1e-7 );
        EXPECT_NEAR( area_with_id( thin.surface, 2 ), 0.0057, 1e-7 );
        // The 12 corners, and up to two crossings of the diagonal of the face per area.
        EXPECT_LE( thin.surface.coordinates.size() / 3, 8u + 12 + 6 );
    }

    TEST( Imprint, KeepsIdsAndOnlyChangesTheArea )
    {
        const auto box = test::box_mesh();
        surface_mesh_view input = box.view();
        std::vector<std::int32_t> ids( 12 );
        for ( std::size_t t = 0; t < 12; ++t ) ids[ t ] = static_cast<std::int32_t>( 10 + t );
        input.surface_ids = ids;
        const auto r = imprint_ok( input, { { { *cylinder_volume( { 1, 1, 1 }, { 1, 1, 1 }, 0.3, 0.4 ) }, 1 } } );
        std::set<std::int32_t> seen;
        for ( std::size_t t = 0; t < r.surface.surface_ids.size(); ++t )
        {
            seen.insert( r.surface.surface_ids[ t ] );
            if ( r.surface.surface_ids[ t ] == 1 ) continue;
            EXPECT_EQ( r.surface.surface_ids[ t ], ids[ r.triangle_sources[ t ] ] );
        }
        EXPECT_EQ( seen.size(), 13u );
    }

    TEST( Imprint, SplitsSegmentsAndSharedEdges )
    {
        // Two boxes with a common face, which is given once; three triangles meet at its
        // edges.
        test::mesh m = test::box_mesh();
        const auto right = test::box_mesh( 1, 0, 0 );
        const index_t offset = m.vertex_count();
        std::vector<index_t> same( right.vertex_count() );
        for ( index_t v = 0; v < right.vertex_count(); ++v )
        {
            const point p = geometry::point_at( right.coords, v );
            same[ v ] = invalid_index;
            for ( index_t u = 0; u < offset; ++u )
                if ( geometry::point_at( m.coords, u ) == p ) same[ v ] = u;
            if ( same[ v ] == invalid_index ) same[ v ] = m.add_vertex( p[ 0 ], p[ 1 ], p[ 2 ] );
        }
        for ( std::size_t t = 0; t < right.tris.size(); t += 3 )
        {
            const index_t a = same[ right.tris[ t ] ], b = same[ right.tris[ t + 1 ] ], c = same[ right.tris[ t + 2 ] ];
            if ( a < offset && b < offset && c < offset ) continue; // the common face
            m.add_triangle( a, b, c );
        }
        const auto vertex_at = [ & ]( const point& p )
        {
            for ( index_t v = 0; v < m.vertex_count(); ++v )
                if ( geometry::point_at( m.coords, v ) == p ) return v;
            return invalid_index;
        };
        const index_t from = vertex_at( { 1, 1, 1 } ), to = vertex_at( { 1, 0, 1 } );
        m.add_segment( from, to );
        const auto r = imprint_ok( m.view(), { { { *box_volume( { 0.8, 0.25, 0.9 }, { 1.2, 0.75, 1.1 } ) }, 1 } } );
        expect_parts_of_the_input( m.view(), r );
        expect_valid( r.surface, true );
        // On top, and on the common face.
        EXPECT_NEAR( area_with_id( r.surface, 1 ), 0.4 * 0.5 + 0.1 * 0.5, 1e-7 );
        // The segment, in order.
        const auto& s = r.surface.segments;
        ASSERT_EQ( s.size(), 6u );
        EXPECT_EQ( s.front(), from );
        EXPECT_EQ( s.back(), to );
        EXPECT_EQ( s[ 1 ], s[ 2 ] );
        EXPECT_EQ( s[ 3 ], s[ 4 ] );
        EXPECT_NEAR( r.surface.coordinates[ 3 * s[ 1 ] + 1 ], 0.75, 1e-7 );
        EXPECT_NEAR( r.surface.coordinates[ 3 * s[ 3 ] + 1 ], 0.25, 1e-7 );
    }

    TEST( Imprint, Volumes )
    {
        const auto box = box_volume( { 0, 1, 2 }, { 3, 4, 5 } );
        ASSERT_TRUE( box );
        EXPECT_TRUE( contains( *box, { 0.1, 1.1, 2.1 } ) );
        EXPECT_FALSE( contains( *box, { -0.1, 1.1, 2.1 } ) );
        EXPECT_FALSE( contains( *box, { 0.1, 1.1, 5.1 } ) );
        const auto cylinder = cylinder_volume( { 1, 1, 1 }, { 1e200, 1e200, 0 }, 0.5, 2, 64 );
        ASSERT_TRUE( cylinder );
        const double along = std::sqrt( 0.5 );
        EXPECT_TRUE( contains( *cylinder, { 1 + 1.9 * along, 1 + 1.9 * along, 1.49 } ) );
        EXPECT_FALSE( contains( *cylinder, { 1 + 2.1 * along, 1 + 2.1 * along, 1 } ) );
        EXPECT_TRUE( contains( *cylinder, { 1 + 0.49 * along, 1 - 0.49 * along, 1 } ) );
        EXPECT_FALSE( contains( *cylinder, { 1 + 0.51 * along, 1 - 0.51 * along, 1 } ) );

        const double nan = std::numeric_limits<double>::quiet_NaN();
        const std::vector<point> square{ { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 } };
        EXPECT_FALSE( box_volume( { 0, 0, 1 }, { 1, 1, 0 } ) );
        EXPECT_FALSE( box_volume( { 0, 0, 1 }, { 1, 1, 1 } ) ); // flat
        EXPECT_FALSE( box_volume( { 0, 0, nan }, { 1, 1, 1 } ) );
        EXPECT_TRUE( prism_volume( square, 1 ) );
        EXPECT_FALSE( prism_volume( square, 0 ) );
        EXPECT_FALSE( prism_volume( std::span( square ).first( 2 ), 1 ) );
        EXPECT_FALSE( prism_volume( std::vector<point>{ { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 } }, 1 ) );
        EXPECT_FALSE( prism_volume( std::vector<point>{ { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0.1 } }, 1 ) );
        EXPECT_FALSE( prism_volume( std::vector<point>{ { 0, 0, 0 }, { 2, 0, 0 }, { 0.5, 0.5, 0 }, { 0, 2, 0 } }, 1 ) );
        EXPECT_FALSE( cylinder_volume( { 0, 0, 0 }, { 0, 0, 0 }, 1, 1 ) );
        EXPECT_FALSE( cylinder_volume( { 0, 0, 0 }, { 0, 0, 1 }, -1, 1 ) );
        EXPECT_FALSE( cylinder_volume( { 0, 0, 0 }, { 0, 0, 1 }, 1, 1, 2 ) );
    }

    TEST( Imprint, Errors )
    {
        const auto box = test::box_mesh();
        const convex_volume top = *box_volume( { 0.2, 0.2, 0.9 }, { 0.5, 0.5, 1.1 } );
        const auto expect_invalid = []( const surface_mesh_view& input, const imprint_area& area )
        {
            const auto r = imprint( input, std::vector<imprint_area>{ area } );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
        };
        expect_invalid( box.view(), { { *box_volume( { 2, 2, 2 }, { 3, 3, 3 } ) }, 1 } );             // beside
        expect_invalid( box.view(), { { *box_volume( { 0.2, 0.2, 0.2 }, { 0.3, 0.3, 0.3 } ) }, 1 } ); // inside
        expect_invalid( box.view(), { {}, 1 } );
        expect_invalid( box.view(), { { convex_volume{} }, 1 } );
        expect_invalid( box.view(), { { convex_volume{ { { { 0, 0, 0 }, 1 } } } }, 1 } );
        surface_mesh_view bad = box.view();
        const std::vector<std::int32_t> ids( 11 );
        bad.surface_ids = ids;
        expect_invalid( bad, { { top }, 1 } );
        auto triangles = box.tris;
        triangles[ 4 ] = 8;
        expect_invalid( { box.coords, triangles }, { { top }, 1 } );
        auto coordinates = box.coords;
        coordinates[ 5 ] = std::numeric_limits<double>::infinity();
        expect_invalid( { coordinates, box.tris }, { { top }, 1 } );
        // No areas: the surface as it is.
        EXPECT_EQ( imprint_ok( box.view(), {} ).surface.triangles, box.tris );
    }
} // namespace tetramesh
