// Uses only the returned arrays.

#include "meshes.hpp"
#include "tetramesh/geometry/location.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/mesh_validation.hpp>
#include "tetramesh/delaunay/triangulation.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using geometry::point3d;
        using geometry::sign;

        std::vector<point3d> points_of( const test::mesh& m )
        {
            std::vector<point3d> p;
            for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
                p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
            return p;
        }

        double signed_volume_of_surface( const test::mesh& m )
        {
            const auto p = points_of( m );
            double v = 0;
            for ( std::size_t t = 0; t < m.tris.size(); t += 3 )
            {
                const point3d& a = p[ m.tris[ t ] ];
                const point3d& b = p[ m.tris[ t + 1 ] ];
                const point3d& c = p[ m.tris[ t + 2 ] ];
                v += a[ 0 ] * ( b[ 1 ] * c[ 2 ] - b[ 2 ] * c[ 1 ] ) - a[ 1 ] * ( b[ 0 ] * c[ 2 ] - b[ 2 ] * c[ 0 ] ) +
                     a[ 2 ] * ( b[ 0 ] * c[ 1 ] - b[ 1 ] * c[ 0 ] );
            }
            return v / 6.0;
        }

        double tet_volume( const std::vector<double>& x, const index_t* v )
        {
            auto P = [ & ]( index_t i )
            {
                return point3d{ x[ 3 * i ], x[ 3 * i + 1 ], x[ 3 * i + 2 ] };
            };
            const point3d a = P( v[ 0 ] ), b = P( v[ 1 ] ), c = P( v[ 2 ] ), d = P( v[ 3 ] );
            const double ux = b[ 0 ] - a[ 0 ], uy = b[ 1 ] - a[ 1 ], uz = b[ 2 ] - a[ 2 ];
            const double vx = c[ 0 ] - a[ 0 ], vy = c[ 1 ] - a[ 1 ], vz = c[ 2 ] - a[ 2 ];
            const double wx = d[ 0 ] - a[ 0 ], wy = d[ 1 ] - a[ 1 ], wz = d[ 2 ] - a[ 2 ];
            return ( ux * ( vy * wz - vz * wy ) - uy * ( vx * wz - vz * wx ) + uz * ( vx * wy - vy * wx ) ) / 6.0;
        }

        double triangle_area( const std::vector<double>& x, index_t a, index_t b, index_t c )
        {
            const double ux = x[ 3 * b ] - x[ 3 * a ], uy = x[ 3 * b + 1 ] - x[ 3 * a + 1 ],
                         uz = x[ 3 * b + 2 ] - x[ 3 * a + 2 ];
            const double vx = x[ 3 * c ] - x[ 3 * a ], vy = x[ 3 * c + 1 ] - x[ 3 * a + 1 ],
                         vz = x[ 3 * c + 2 ] - x[ 3 * a + 2 ];
            const double cx = uy * vz - uz * vy, cy = uz * vx - ux * vz, cz = ux * vy - uy * vx;
            return 0.5 * std::sqrt( cx * cx + cy * cy + cz * cz );
        }

        // For surfaces that all bound the meshed volume.
        void check_mesh( const test::mesh& m, const generate_result& result, const std::string& name,
                         bool default_rule = true )
        {
            const tet_mesh& out = result.mesh;
            const std::size_t n = m.coords.size() / 3;
            ASSERT_EQ( out.input_vertex_count, n ) << name;
            ASSERT_EQ( out.coordinates.size(), 3 * ( n + out.steiner_points.size() ) ) << name;
            for ( std::size_t i = 0; i < 3 * n; ++i ) ASSERT_EQ( out.coordinates[ i ], m.coords[ i ] ) << name;
            const std::size_t nt = out.tetrahedra.size() / 4;
            ASSERT_GT( nt, 0u ) << name;
            ASSERT_EQ( out.tetrahedron_regions.size(), nt );
            ASSERT_EQ( out.neighbors.size(), 4 * nt );
            ASSERT_EQ( result.statistics.tetrahedra, nt );

            // From the records of the added points.
            geometry::point_store s( points_of( m ) );
            for ( const auto& sp : out.steiner_points )
                ASSERT_NE( sp.kind == steiner_kind::facet ? s.add_facet_point( sp.a, sp.b, sp.c, sp.t, sp.s )
                                                          : s.add_implicit( sp.a, sp.b, sp.t ),
                           invalid_index )
                    << name;
            for ( std::size_t t = 0; t < nt; ++t )
            {
                const index_t* v = &out.tetrahedra[ 4 * t ];
                ASSERT_EQ( geometry::orient3d( s, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ), sign::positive )
                    << name << " tet " << t;
            }
            for ( std::size_t t = 0; t < nt; ++t )
            {
                for ( int i = 0; i < 4; ++i )
                {
                    const index_t nb = out.neighbors[ 4 * t + static_cast<std::size_t>( i ) ];
                    if ( nb == invalid_index ) continue;
                    std::set<index_t> f;
                    for ( int k = 0; k < 4; ++k )
                        if ( k != i ) f.insert( out.tetrahedra[ 4 * t + static_cast<std::size_t>( k ) ] );
                    int back = 0;
                    for ( int j = 0; j < 4; ++j )
                    {
                        if ( out.neighbors[ 4 * nb + static_cast<index_t>( j ) ] != t ) continue;
                        std::set<index_t> g;
                        for ( int k = 0; k < 4; ++k )
                            if ( k != j ) g.insert( out.tetrahedra[ 4 * nb + static_cast<index_t>( k ) ] );
                        if ( g == f ) ++back;
                    }
                    ASSERT_EQ( back, 1 ) << name;
                }
            }
            const std::size_t nb = out.boundary_triangles.size() / 3;
            ASSERT_EQ( out.boundary_triangle_sources.size(), nb );
            ASSERT_EQ( out.boundary_triangle_tetrahedra.size(), nb );
            const std::vector<index_t>& sources = out.surface_triangles.empty() ? m.tris : out.surface_triangles;
            double area = 0;
            for ( std::size_t b = 0; b < nb; ++b )
            {
                const index_t src = out.boundary_triangle_sources[ b ];
                // Groups that are only nearly coplanar have no exact plane.
                for ( int k = 0; k < 3 && out.coplanar_tolerance == 0; ++k )
                {
                    ASSERT_EQ( geometry::orient3d( s, sources[ 3 * src ], sources[ 3 * src + 1 ],
                                                   sources[ 3 * src + 2 ],
                                                   out.boundary_triangles[ 3 * b + static_cast<std::size_t>( k ) ] ),
                               sign::zero )
                        << name;
                }
                // Outward: the tetrahedron is behind the triangle.
                const index_t owner = out.boundary_triangle_tetrahedra[ b ];
                index_t apex = invalid_index;
                for ( int k = 0; k < 4; ++k )
                {
                    const index_t v = out.tetrahedra[ 4 * owner + static_cast<index_t>( k ) ];
                    if ( v != out.boundary_triangles[ 3 * b ] && v != out.boundary_triangles[ 3 * b + 1 ] &&
                         v != out.boundary_triangles[ 3 * b + 2 ] )
                        apex = v;
                }
                ASSERT_NE( apex, invalid_index ) << name;
                ASSERT_EQ( geometry::orient3d( s, out.boundary_triangles[ 3 * b ], out.boundary_triangles[ 3 * b + 1 ],
                                               out.boundary_triangles[ 3 * b + 2 ], apex ),
                           sign::negative )
                    << name << ": boundary triangle not outward";
                area += triangle_area( out.coordinates, out.boundary_triangles[ 3 * b ],
                                       out.boundary_triangles[ 3 * b + 1 ], out.boundary_triangles[ 3 * b + 2 ] );
            }
            double volume = 0;
            for ( std::size_t t = 0; t < nt; ++t ) volume += tet_volume( out.coordinates, &out.tetrahedra[ 4 * t ] );
            if ( default_rule )
            {
                double surface_area = 0;
                for ( std::size_t t = 0; t < m.tris.size(); t += 3 )
                    surface_area += triangle_area( m.coords, m.tris[ t ], m.tris[ t + 1 ], m.tris[ t + 2 ] );
                EXPECT_NEAR( area, surface_area, 1e-9 * surface_area ) << name;
                const double expected = std::fabs( signed_volume_of_surface( m ) );
                // Merging can move the surface by the tolerance.
                EXPECT_NEAR( volume, expected, 1e-9 * expected + out.coplanar_tolerance * area ) << name;
                // Centroids are inside the surface. Slivers are skipped: their rounded
                // centroid can be on either side.
                if ( nt <= 4000 )
                {
                    const auto pts = points_of( m );
                    std::vector<std::array<index_t, 3>> tris;
                    for ( std::size_t t = 0; t < m.tris.size(); t += 3 )
                        tris.push_back( { m.tris[ t ], m.tris[ t + 1 ], m.tris[ t + 2 ] } );
                    for ( std::size_t t = 0; t < nt; t += 1 + nt / 300 )
                    {
                        double longest = 0;
                        for ( int i = 0; i < 4; ++i )
                            for ( int j = i + 1; j < 4; ++j )
                            {
                                const index_t a = out.tetrahedra[ 4 * t + static_cast<std::size_t>( i ) ];
                                const index_t b = out.tetrahedra[ 4 * t + static_cast<std::size_t>( j ) ];
                                double d2 = 0;
                                for ( int k = 0; k < 3; ++k )
                                {
                                    const double d = out.coordinates[ 3 * a + static_cast<index_t>( k ) ] -
                                                     out.coordinates[ 3 * b + static_cast<index_t>( k ) ];
                                    d2 += d * d;
                                }
                                longest = std::max( longest, std::sqrt( d2 ) );
                            }
                        if ( tet_volume( out.coordinates, &out.tetrahedra[ 4 * t ] ) <
                             1e-9 * longest * longest * longest )
                            continue;
                        point3d c{ 0, 0, 0 };
                        for ( int k = 0; k < 4; ++k )
                        {
                            const index_t v = out.tetrahedra[ 4 * t + static_cast<std::size_t>( k ) ];
                            c[ 0 ] += out.coordinates[ 3 * v ] / 4;
                            c[ 1 ] += out.coordinates[ 3 * v + 1 ] / 4;
                            c[ 2 ] += out.coordinates[ 3 * v + 2 ] / 4;
                        }
                        ASSERT_EQ( geometry::locate_in_polyhedron( c, pts, tris ),
                                   geometry::polyhedron_location::inside )
                            << name << " tet " << t;
                    }
                }
            }
        }

        struct shape
        {
            std::string name;
            test::mesh m;
        };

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
                { "flat star", test::star_prism_mesh( 7, 3.0, 0.4, 0.05 ) },
                { "needle cone", test::needle_cone_mesh() },
                { "slabs", test::stacked_slabs_mesh( 73, 8 ) },
            };
        }

        TEST( Generate, TestShapesDefaultRule )
        {
            for ( const bool merge : { false, true } )
                for ( const auto& s : shapes() )
                {
                    generate_options o;
                    o.merge_coplanar_facets = merge;
                    auto r = generate( s.m.view(), o );
                    ASSERT_TRUE( r ) << s.name << ": " << r.error().message;
                    check_mesh( s.m, r.value(), s.name );
                    if ( HasFatalFailure() ) return;
                    EXPECT_EQ( r.value().statistics.regions, 1u ) << s.name;
                }
        }

        TEST( Generate, HollowBoxLeavesTheCavityEmpty )
        {
            const auto m = test::hollow_box_mesh();
            auto r = generate( m.view() );
            ASSERT_TRUE( r );
            EXPECT_EQ( r.value().statistics.hole_spaces, 1u );
            double volume = 0;
            for ( std::size_t t = 0; t < r.value().mesh.tetrahedra.size(); t += 4 )
                volume += tet_volume( r.value().mesh.coordinates, &r.value().mesh.tetrahedra[ t ] );
            EXPECT_NEAR( volume, 27.0 - 1.0, 1e-12 );
        }

        // A box in the cavity of a hollow box.
        test::mesh island_mesh()
        {
            test::mesh m = test::box_mesh( 0, 0, 0, 5, 5, 5 );
            m.append( test::box_mesh( 1, 1, 1, 3, 3, 3 ), true );
            m.append( test::box_mesh( 2, 2, 2, 1, 1, 1 ) );
            return m;
        }

        TEST( Generate, DeepNestingNeedsSeeds )
        {
            const auto m = island_mesh();
            auto r = generate( m.view() );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::unsupported_geometry );

            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 7 }, { { 2.5, 2.5, 2.5 }, 9 } };
            generate_options opt;
            opt.region_seeds = seeds;
            auto s = generate( m.view(), opt );
            ASSERT_TRUE( s ) << s.error().message;
            check_mesh( m, s.value(), "island", /*default_rule=*/false );
            EXPECT_EQ( s.value().statistics.regions, 2u );
            EXPECT_EQ( s.value().statistics.hole_spaces, 1u );
            std::map<std::int32_t, double> vol;
            for ( std::size_t t = 0; t < s.value().mesh.tetrahedron_regions.size(); ++t )
                vol[ s.value().mesh.tetrahedron_regions[ t ] ] +=
                    tet_volume( s.value().mesh.coordinates, &s.value().mesh.tetrahedra[ 4 * t ] );
            EXPECT_NEAR( vol[ 7 ], 125.0 - 27.0, 1e-9 );
            EXPECT_NEAR( vol[ 9 ], 1.0, 1e-12 );
        }

        TEST( Generate, SeedSelectsOnlyItsSpace )
        {
            test::mesh two = test::box_mesh();
            two.append( test::box_mesh( 3, 0, 0, 1, 1, 1 ) );
            const region_seed seeds[] = { { { 3.5, 0.5, 0.5 }, 4 } };
            generate_options opt;
            opt.region_seeds = seeds;
            auto r = generate( two.view(), opt );
            ASSERT_TRUE( r ) << r.error().message;
            check_mesh( two, r.value(), "one of two", false );
            for ( std::int32_t id : r.value().mesh.tetrahedron_regions ) EXPECT_EQ( id, 4 );
            double volume = 0;
            for ( std::size_t t = 0; t < r.value().mesh.tetrahedra.size(); t += 4 )
                volume += tet_volume( r.value().mesh.coordinates, &r.value().mesh.tetrahedra[ t ] );
            EXPECT_NEAR( volume, 1.0, 1e-12 );
        }

        TEST( Generate, InvalidSeedsAndInputAreRejected )
        {
            const auto m = test::hollow_box_mesh();
            auto try_seeds = [ & ]( std::vector<region_seed> seeds )
            {
                generate_options opt;
                opt.region_seeds = seeds;
                return generate( m.view(), opt );
            };
            // Outside.
            auto a = try_seeds( { { { 10, 10, 10 }, 1 } } );
            ASSERT_FALSE( a );
            EXPECT_EQ( a.error().code, error_code::invalid_input );
            // On the surface.
            for ( const auto& p : { std::array<double, 3>{ 0, 0, 0 }, std::array<double, 3>{ 1.5, 1.5, 1.0 } } )
            {
                auto b = try_seeds( { { p, 1 } } );
                ASSERT_FALSE( b );
                EXPECT_EQ( b.error().code, error_code::invalid_input ) << b.error().message;
            }
            // Two ids for one space.
            auto c = try_seeds( { { { 0.5, 0.5, 0.5 }, 1 }, { { 2.5, 2.5, 2.5 }, 2 } } );
            ASSERT_FALSE( c );
            EXPECT_EQ( c.error().code, error_code::invalid_input );
            auto d = try_seeds( { { { std::nan( "" ), 0, 0 }, 1 } } );
            ASSERT_FALSE( d );
            // Open surface.
            test::mesh open = test::box_mesh();
            open.tris.resize( open.tris.size() - 3 );
            auto e = generate( open.view() );
            ASSERT_FALSE( e );
            EXPECT_EQ( e.error().code, error_code::invalid_input );
        }

        TEST( Generate, LargerInputsAndSteinerPoints )
        {
            std::size_t points = 0;
            for ( const auto& s : { shape{ "sphere 20x40", test::uv_sphere_mesh( 20, 40 ) },
                                    shape{ "star 40", test::star_prism_mesh( 40, 2.0, 1.6, 1.0 ) },
                                    shape{ "slabs 20", test::stacked_slabs_mesh( 1, 20 ) } } )
            {
                generate_options o;
                o.merge_coplanar_facets = false;
                auto r = generate( s.m.view(), o );
                ASSERT_TRUE( r ) << s.name << ": " << r.error().message;
                check_mesh( s.m, r.value(), s.name );
                if ( HasFatalFailure() ) return;
                points += r.value().statistics.steiner_points;
            }
            EXPECT_GT( points, 0u );
        }

        bool has_kind( const mesh_validation_report& r, mesh_issue_kind k )
        {
            for ( const auto& is : r.issues )
                if ( is.kind == k ) return true;
            return false;
        }

        TEST( ValidateMesh, DetectsCorruptions )
        {
            const auto m = test::star_prism_mesh(); // has added points
            generate_options o;
            o.merge_coplanar_facets = false;
            auto gen = generate( m.view(), o );
            ASSERT_TRUE( gen );
            const tet_mesh good = gen.value().mesh;
            ASSERT_FALSE( good.steiner_points.empty() );
            auto expect = [ & ]( const char* what, mesh_issue_kind kind, auto&& corrupt )
            {
                tet_mesh bad = good;
                corrupt( bad );
                const auto rep = validate_mesh( bad, m.view() );
                EXPECT_FALSE( rep.is_valid() ) << what;
                EXPECT_TRUE( has_kind( rep, kind ) )
                    << what << ": " << ( rep.issues.empty() ? "" : rep.issues.front().detail );
            };
            expect( "swapped vertices", mesh_issue_kind::non_positive_tetrahedron,
                    []( tet_mesh& x )
                    {
                        std::swap( x.tetrahedra[ 0 ], x.tetrahedra[ 1 ] );
                    } );
            expect( "vertex out of range", mesh_issue_kind::invalid_tetrahedron,
                    []( tet_mesh& x )
                    {
                        x.tetrahedra[ 5 ] = static_cast<index_t>( x.coordinates.size() );
                    } );
            expect( "repeated vertex", mesh_issue_kind::invalid_tetrahedron,
                    []( tet_mesh& x )
                    {
                        x.tetrahedra[ 1 ] = x.tetrahedra[ 0 ];
                    } );
            expect( "duplicated tetrahedron", mesh_issue_kind::malformed_arrays,
                    []( tet_mesh& x )
                    {
                        x.tetrahedra.insert( x.tetrahedra.end(), x.tetrahedra.begin(), x.tetrahedra.begin() + 4 );
                    } );
            expect( "duplicated tetrahedron (consistent arrays)", mesh_issue_kind::non_conforming_face,
                    []( tet_mesh& x )
                    {
                        x.tetrahedra.insert( x.tetrahedra.end(), x.tetrahedra.begin(), x.tetrahedra.begin() + 4 );
                        x.tetrahedron_regions.push_back( x.tetrahedron_regions[ 0 ] );
                        x.neighbors.insert( x.neighbors.end(), 4, invalid_index );
                    } );
            expect( "wrong neighbor", mesh_issue_kind::wrong_neighbor,
                    []( tet_mesh& x )
                    {
                        for ( auto& nb : x.neighbors )
                            if ( nb != invalid_index )
                            {
                                nb = ( nb + 1 ) % static_cast<index_t>( x.tetrahedron_regions.size() );
                                break;
                            }
                    } );
            expect( "removed boundary triangle", mesh_issue_kind::wrong_boundary_triangle,
                    []( tet_mesh& x )
                    {
                        x.boundary_triangles.resize( x.boundary_triangles.size() - 3 );
                        x.boundary_triangle_sources.pop_back();
                        x.boundary_triangle_tetrahedra.pop_back();
                        x.boundary_triangle_surface_ids.pop_back();
                    } );
            expect( "inward boundary triangle", mesh_issue_kind::wrong_boundary_triangle,
                    []( tet_mesh& x )
                    {
                        std::swap( x.boundary_triangles[ 1 ], x.boundary_triangles[ 2 ] );
                    } );
            expect( "Steiner parameter changed", mesh_issue_kind::invalid_steiner_point,
                    []( tet_mesh& x )
                    {
                        x.steiner_points[ 0 ].t = geometry::quantize_lnc_parameter( x.steiner_points[ 0 ].t + 0x1p-20 );
                    } );
            expect( "Steiner coordinate changed", mesh_issue_kind::invalid_steiner_point,
                    [ & ]( tet_mesh& x )
                    {
                        double& v = x.coordinates[ 3 * x.input_vertex_count ];
                        v = std::nextafter( v, 1e300 );
                    } );
            expect( "Steiner z coordinate changed", mesh_issue_kind::invalid_steiner_point,
                    [ & ]( tet_mesh& x )
                    {
                        double& v = x.coordinates[ 3 * x.input_vertex_count + 2 ];
                        v = std::nextafter( v, 1e300 );
                    } );
            expect( "input coordinate changed", mesh_issue_kind::malformed_arrays,
                    []( tet_mesh& x )
                    {
                        x.coordinates[ 0 ] = std::nextafter( x.coordinates[ 0 ], 1e300 );
                    } );
        }

        // Two coplanar triangles exchanged: only the check of the coverage can notice.
        TEST( ValidateMesh, DetectsWrongFacetAssignmentInTheSamePlane )
        {
            const auto m = test::box_mesh();
            generate_options o;
            o.merge_coplanar_facets = false;
            auto gen = generate( m.view(), o );
            ASSERT_TRUE( gen );
            tet_mesh bad = gen.value().mesh;
            geometry::point_store s( points_of( m ) );
            bool swapped = false;
            for ( std::size_t i = 0; i < bad.boundary_triangle_sources.size() && !swapped; ++i )
            {
                for ( std::size_t j = i + 1; j < bad.boundary_triangle_sources.size() && !swapped; ++j )
                {
                    const index_t a = bad.boundary_triangle_sources[ i ], b = bad.boundary_triangle_sources[ j ];
                    if ( a == b ) continue;
                    bool coplanar = true;
                    for ( int k = 0; k < 3; ++k )
                        coplanar = coplanar &&
                                   geometry::orient3d( s, m.tris[ 3 * a ], m.tris[ 3 * a + 1 ], m.tris[ 3 * a + 2 ],
                                                       m.tris[ 3 * b + static_cast<index_t>( k ) ] ) == sign::zero;
                    if ( !coplanar ) continue;
                    std::swap( bad.boundary_triangle_sources[ i ], bad.boundary_triangle_sources[ j ] );
                    swapped = true;
                }
            }
            ASSERT_TRUE( swapped );
            const auto rep = validate_mesh( bad, m.view() );
            EXPECT_TRUE( has_kind( rep, mesh_issue_kind::facet_not_covered ) );
        }

        TEST( ValidateMesh, UncoveredFacetsWithSeeds )
        {
            test::mesh two = test::box_mesh();
            two.append( test::box_mesh( 3, 0, 0, 1, 1, 1 ) );
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 } };
            generate_options opt;
            opt.region_seeds = seeds;
            auto r = generate( two.view(), opt );
            ASSERT_TRUE( r );
            const auto rep = validate_mesh( r.value().mesh, two.view() );
            EXPECT_TRUE( rep.is_valid() );
            EXPECT_EQ( rep.uncovered_facets, 12u ); // the box without a seed
        }

        TEST( Generate, FacesInsideARegionAreKept )
        {
            const auto m = test::hollow_box_mesh();
            const std::vector<region_seed> seeds{ { { 0.1, 0.1, 0.1 }, 1 }, { { 1.5, 1.5, 1.5 }, 1 } };
            for ( const bool plc : { false, true } )
            {
                generate_options opt;
                opt.plc = plc;
                opt.region_seeds = seeds;
                const auto r = generate( m.view(), opt );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_EQ( r->statistics.regions, 1u );
                EXPECT_EQ( validate_mesh( r->mesh, m.view() ).uncovered_facets, 0u );
                const auto refined = refine_mesh( r->mesh, m.view(), {} );
                ASSERT_TRUE( refined ) << refined.error().message;
                EXPECT_EQ( validate_mesh( refined->mesh, m.view() ).uncovered_facets, 0u );
            }
        }

        TEST( GenerateErrors, StageAndElements )
        {
            test::mesh open = test::box_mesh();
            open.tris.resize( open.tris.size() - 3 );
            auto a = generate( open.view() );
            ASSERT_FALSE( a );
            EXPECT_EQ( a.error().stage, failure_stage::input_validation );
            EXPECT_FALSE( a.error().elements.empty() );
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 }, { { 9, 9, 9 }, 2 } };
            generate_options opt;
            opt.region_seeds = seeds;
            auto b = generate( test::box_mesh().view(), opt );
            ASSERT_FALSE( b );
            EXPECT_EQ( b.error().stage, failure_stage::region_classification );
            ASSERT_EQ( b.error().elements.size(), 1u );
            EXPECT_EQ( b.error().elements[ 0 ], 1u );
            auto c = generate( island_mesh().view() );
            ASSERT_FALSE( c );
            EXPECT_EQ( c.error().stage, failure_stage::region_classification );
            EXPECT_EQ( to_string( failure_stage::segment_recovery ), "segment_recovery" );
        }

        TEST( WriteVtu, StructureAndCounts )
        {
            const auto m = test::hollow_box_mesh();
            auto r = generate( m.view() );
            ASSERT_TRUE( r );
            std::ostringstream os;
            io::write_vtu( r.value().mesh, os );
            const std::string x = os.str();
            const std::size_t nv = r.value().mesh.coordinates.size() / 3, nt = r.value().mesh.tetrahedra.size() / 4;
            EXPECT_NE( x.find( "NumberOfPoints=\"" + std::to_string( nv ) + "\"" ), std::string::npos );
            EXPECT_NE( x.find( "NumberOfCells=\"" + std::to_string( nt ) + "\"" ), std::string::npos );
            EXPECT_NE( x.find( "</VTKFile>" ), std::string::npos );
            EXPECT_NE( x.find( "\n" + std::to_string( 4 * nt ) + "\n" ), std::string::npos );
            std::size_t tens = 0;
            for ( std::size_t pos = x.find( "\"types\"" ); ( pos = x.find( "\n10\n", pos ) ) != std::string::npos;
                  pos += 3 )
                ++tens;
            EXPECT_EQ( tens, nt );
        }
    } // namespace
} // namespace tetramesh
