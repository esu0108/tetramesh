#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/sos.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <set>
#include <span>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        using geometry::sign;

        std::vector<point3d> lattice( int n, double scale = 1.0, double offset = 0.0 )
        {
            std::vector<point3d> p;
            for ( int i = 0; i < n; ++i )
                for ( int j = 0; j < n; ++j )
                    for ( int k = 0; k < n; ++k )
                        p.push_back( { i * scale + offset, j * scale - offset, k * scale + 0.5 * offset } );
            return p;
        }

        std::vector<point3d> sphere5_with_center()
        {
            std::vector<point3d> p{ { 0, 0, 0 } };
            for ( int x = -5; x <= 5; ++x )
                for ( int y = -5; y <= 5; ++y )
                    for ( int z = -5; z <= 5; ++z )
                        if ( x * x + y * y + z * z == 25 ) p.push_back( { double( x ), double( y ), double( z ) } );
            return p;
        }

        std::vector<point3d> random_points( std::size_t n, std::uint64_t seed )
        {
            std::mt19937_64 rng( seed );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            std::vector<point3d> p( n );
            for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
            return p;
        }

        triangulation build_ok( const std::vector<point3d>& p, const delaunay_options& opt = {} )
        {
            delaunay_statistics statistics;
            auto r = triangulation::build( p, opt, &statistics );
            EXPECT_TRUE( r.has_value() ) << ( r.has_value() ? "" : r.error().message );
            EXPECT_EQ( statistics.walk_fallbacks, 0u );
            EXPECT_EQ( statistics.inserted_points + statistics.duplicate_points, p.size() );
            return std::move( r ).value();
        }

        void expect_valid( const triangulation& tr, check_level level )
        {
            const auto c = check_triangulation( tr, level );
            EXPECT_TRUE( c.ok ) << c.message;
        }

        std::set<std::array<index_t, 4>> tet_set( const triangulation& tr )
        {
            std::set<std::array<index_t, 4>> s;
            for ( auto t : tr.finite_tetrahedra() )
            {
                std::sort( t.begin(), t.end() );
                s.insert( t );
            }
            return s;
        }

        std::vector<index_t> shuffled( std::size_t n, std::uint64_t seed )
        {
            std::vector<index_t> o( n );
            for ( std::size_t i = 0; i < n; ++i ) o[ i ] = static_cast<index_t>( i );
            std::mt19937_64 rng( seed );
            std::shuffle( o.begin(), o.end(), rng );
            return o;
        }

        TEST( SoS, InsphereNeverZeroOnCosphericalPointsAndAntisymmetric )
        {
            const auto p = sphere5_with_center(); // p[ 1 .. ] are cospherical
            const geometry::point_store store( p );
            int checked = 0;
            for ( std::size_t a = 1; a < p.size(); a += 3 )
                for ( std::size_t b = 2; b < p.size(); b += 5 )
                    for ( std::size_t c = 3; c < p.size(); c += 7 )
                        for ( std::size_t d = 4; d < p.size(); d += 4 )
                            for ( std::size_t e = 5; e < p.size(); e += 6 )
                            {
                                std::set<std::size_t> ids{ a, b, c, d, e };
                                if ( ids.size() != 5 ) continue;
                                if ( geometry::orient3d( p[ a ], p[ b ], p[ c ], p[ d ] ) == sign::zero ) continue;
                                auto I = []( std::size_t i )
                                {
                                    return static_cast<index_t>( i );
                                };
                                const sign s = insphere_sos( store, I( a ), I( b ), I( c ), I( d ), I( e ) );
                                ASSERT_NE( s, sign::zero );
                                ASSERT_EQ( insphere_sos( store, I( b ), I( a ), I( c ), I( d ), I( e ) ), -s );
                                ++checked;
                            }
            EXPECT_GT( checked, 50 );
        }

        TEST( Predicates, CoplanarIncircle )
        {
            // In the plane z = x + y.
            const std::vector<point3d> pts{ { 0, 0, 0 }, { 4, 0, 4 }, { 0, 4, 4 }, { 1, 1, 2 }, { 10, -10, 0 },
                                            { 4, 4, 8 }, { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 } };
            const geometry::point_store s( pts );
            using geometry::incircle_coplanar;
            ASSERT_EQ( geometry::orient3d( s, 0, 1, 2, 3 ), sign::zero );
            ASSERT_EQ( geometry::orient3d( s, 0, 1, 2, 4 ), sign::zero );
            EXPECT_EQ( incircle_coplanar( s, 0, 1, 2, 3 ), sign::positive );
            EXPECT_EQ( incircle_coplanar( s, 0, 2, 1, 3 ), sign::positive );
            EXPECT_EQ( incircle_coplanar( s, 0, 1, 2, 4 ), sign::negative );
            // A square in the projection to xy, but not cocircular in 3D.
            EXPECT_NE( incircle_coplanar( s, 0, 1, 2, 5 ), sign::zero );
            EXPECT_EQ( incircle_coplanar( s, 6, 7, 8, 9 ), sign::zero );
        }

        // How far each level looks.
        TEST( CheckLevels, OverlapAndHullOfADomain )
        {
            const auto domain = []( const std::vector<point3d>& p, const std::vector<std::array<index_t, 4>>& tets )
            {
                auto r = triangulation::from_tetrahedra( geometry::point_store( p ), tets );
                EXPECT_TRUE( r.has_value() ) << ( r.has_value() ? "" : r.error().message );
                return std::move( r ).value();
            };
            const auto ok = []( const triangulation& tr, check_level level )
            {
                return check_triangulation( tr, level ).ok;
            };
            const triangulation one =
                domain( { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, { { 0, 1, 2, 3 } } );
            EXPECT_TRUE( ok( one, check_level::neighbors ) );
            EXPECT_TRUE( ok( one, check_level::structure ) );

            // Two overlapping tetrahedra that are not neighbors.
            const triangulation overlapping = domain( { { 0, 0, 0 },
                                                        { 1, 0, 0 },
                                                        { 0, 1, 0 },
                                                        { 0, 0, 1 },
                                                        { 0.1, 0.1, 0.1 },
                                                        { 1.1, 0.1, 0.1 },
                                                        { 0.1, 1.1, 0.1 },
                                                        { 0.1, 0.1, 1.1 } },
                                                      { { 0, 1, 2, 3 }, { 4, 5, 6, 7 } } );
            EXPECT_TRUE( ok( overlapping, check_level::neighbors ) );
            EXPECT_FALSE( ok( overlapping, check_level::structure ) );

            // Not convex along the edge 12.
            const triangulation dented = domain( { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 3, 3, -2 } },
                                                 { { 0, 1, 2, 3 }, { 1, 2, 3, 4 } } );
            EXPECT_TRUE( ok( dented, check_level::domain ) );
            EXPECT_FALSE( ok( dented, check_level::structure ) );
        }

        TEST( FromTetrahedra, WrongOrientationIsRejected )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
            const std::array<index_t, 4> right{ 0, 1, 2, 3 }, wrong{ 1, 0, 2, 3 };
            EXPECT_TRUE( triangulation::from_tetrahedra( geometry::point_store( p ), std::span( &right, 1 ) ) );
            EXPECT_FALSE( triangulation::from_tetrahedra( geometry::point_store( p ), std::span( &wrong, 1 ) ) );
        }

        TEST( Delaunay, RandomPointsGlobalCheck )
        {
            const auto p = random_points( 300, 2 );
            const auto tr = build_ok( p );
            expect_valid( tr, check_level::global );
        }

        TEST( Delaunay, MinimalTetrahedron )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
            const auto tr = build_ok( p );
            expect_valid( tr, check_level::global );
            EXPECT_EQ( tr.finite_tetrahedra().size(), 1u );
        }

        TEST( Delaunay, LatticeIsHighlyDegenerate )
        {
            // Every cube has 8 cospherical vertices.
            const auto tr = build_ok( lattice( 5 ) );
            expect_valid( tr, check_level::global );
            // 6 * the volume of the cube.
            double vol6 = 0;
            const auto& S = tr.store();
            for ( const auto& t : tr.finite_tetrahedra() )
            {
                const point3d a = S.approx( t[ 0 ] ), b = S.approx( t[ 1 ] ), c = S.approx( t[ 2 ] ),
                              d = S.approx( t[ 3 ] );
                const double ux = b[ 0 ] - a[ 0 ], uy = b[ 1 ] - a[ 1 ], uz = b[ 2 ] - a[ 2 ];
                const double vx = c[ 0 ] - a[ 0 ], vy = c[ 1 ] - a[ 1 ], vz = c[ 2 ] - a[ 2 ];
                const double wx = d[ 0 ] - a[ 0 ], wy = d[ 1 ] - a[ 1 ], wz = d[ 2 ] - a[ 2 ];
                vol6 += ux * ( vy * wz - vz * wy ) - uy * ( vx * wz - vz * wx ) + uz * ( vx * wy - vy * wx );
            }
            EXPECT_EQ( vol6, 384.0 );
        }

        TEST( Delaunay, CosphericalPoints )
        {
            expect_valid( build_ok( sphere5_with_center() ), check_level::global );
        }

        TEST( Delaunay, CoplanarHullFacesWithApex )
        {
            // One large coplanar hull face.
            std::vector<point3d> p;
            for ( int i = 0; i < 6; ++i )
                for ( int j = 0; j < 6; ++j ) p.push_back( { double( i ), double( j ), 0 } );
            p.push_back( { 2.5, 2.5, 3 } );
            p.push_back( { 2.5, 2.5, -0.5 } ); // makes the grid interior
            expect_valid( build_ok( p ), check_level::global );
            p.pop_back();
            expect_valid( build_ok( p ), check_level::global );
        }

        std::vector<point3d> grid_with_apex()
        {
            std::vector<point3d> p;
            for ( int i = 0; i < 5; ++i )
                for ( int j = 0; j < 5; ++j ) p.push_back( { double( i ), double( j ), 0 } );
            p.push_back( { 2, 2, 3 } );
            return p;
        }

        std::vector<point3d> cylinder_rings()
        {
            // Rings of 8 points: many coplanar and cocircular hull faces.
            std::vector<point3d> p;
            const double h = std::sqrt( 0.5 );
            const double xs[ 8 ] = { 1, h, 0, -h, -1, -h, 0, h };
            const double ys[ 8 ] = { 0, h, 1, h, 0, -h, -1, -h };
            for ( int z = 0; z < 3; ++z )
                for ( int k = 0; k < 8; ++k ) p.push_back( { xs[ k ], ys[ k ], double( z ) } );
            return p;
        }

        TEST( Delaunay, InsertionOrderIndependenceOnDegenerateInputs )
        {
            for ( const auto& pts : { lattice( 4 ), sphere5_with_center(), grid_with_apex(), cylinder_rings() } )
            {
                const auto reference = tet_set( build_ok( pts ) );
                for ( std::uint64_t seed = 1; seed <= 6; ++seed )
                {
                    delaunay_options opt;
                    opt.insertion_order = shuffled( pts.size(), seed );
                    const auto tr = build_ok( pts, opt );
                    expect_valid( tr, check_level::local );
                    EXPECT_EQ( tet_set( tr ), reference ) << "seed " << seed;
                }
            }
        }

        TEST( Delaunay, ExactScalingAndTranslationGiveSameCombinatorics )
        {
            const auto reference = tet_set( build_ok( lattice( 4 ) ) );
            for ( double s : { 0x1p-90, 0x1p+100 } )
            {
                EXPECT_EQ( tet_set( build_ok( lattice( 4, s ) ) ), reference ) << s;
            }
            EXPECT_EQ( tet_set( build_ok( lattice( 4, 1.0, 1048576.0 ) ) ), reference );
        }

        TEST( Delaunay, DuplicatePointsAreReportedAndMapped )
        {
            auto p = random_points( 100, 3 );
            p.push_back( p[ 10 ] );
            p.push_back( p[ 20 ] );
            p.push_back( p[ 10 ] );
            const auto tr = build_ok( p );
            expect_valid( tr, check_level::global );
            const auto vop = tr.vertex_of_point();
            EXPECT_EQ( vop[ 100 ], vop[ 10 ] );
            EXPECT_EQ( vop[ 101 ], vop[ 20 ] );
            EXPECT_EQ( vop[ 102 ], vop[ 10 ] );
        }

        TEST( Delaunay, DegenerateInputsAreRejected )
        {
            const std::vector<point3d> coplanar{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 2, 3, 0 } };
            const std::vector<point3d> collinear{ { 0, 0, 0 }, { 1, 1, 1 }, { 2, 2, 2 }, { 3, 3, 3 } };
            const std::vector<point3d> same{ { 1, 2, 3 }, { 1, 2, 3 }, { 1, 2, 3 }, { 1, 2, 3 }, { 1, 2, 3 } };
            const std::vector<point3d> three{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } };
            for ( const auto* p : { &coplanar, &collinear, &same, &three } )
            {
                auto r = triangulation::build( *p );
                ASSERT_FALSE( r.has_value() );
                EXPECT_EQ( r.error().code, error_code::unsupported_geometry );
            }
        }

        TEST( Delaunay, InvalidInputsAreRejected )
        {
            std::vector<point3d> p = random_points( 10, 4 );
            p[ 3 ][ 1 ] = std::numeric_limits<double>::infinity();
            auto r = triangulation::build( p );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::invalid_input );

            p[ 3 ][ 1 ] = 1e300;
            r = triangulation::build( p );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::numerical_failure );

            p[ 3 ][ 1 ] = 0.5;
            delaunay_options opt;
            opt.insertion_order = { 0, 1, 2 };
            r = triangulation::build( p, opt );
            ASSERT_FALSE( r.has_value() );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
        }

        TEST( Delaunay, PointsOnSphereAndCylinderSurfaces )
        {
            std::vector<point3d> sphere, cyl;
            std::mt19937_64 rng( 5 );
            std::uniform_real_distribution<double> u( 0.0, 1.0 );
            for ( int i = 0; i < 150; ++i )
            {
                const double z = 2 * u( rng ) - 1, ph = 2 * std::numbers::pi * u( rng );
                const double r = std::sqrt( 1 - z * z );
                sphere.push_back( { r * std::cos( ph ), r * std::sin( ph ), z } );
                cyl.push_back( { std::cos( ph ), std::sin( ph ), std::floor( 4 * u( rng ) ) } ); // 4 rings
            }
            expect_valid( build_ok( sphere ), check_level::global );
            expect_valid( build_ok( cyl ), check_level::global );
        }

        TEST( Delaunay, NearlyDegenerateUlpPerturbedLattice )
        {
            auto p = lattice( 4 );
            std::mt19937_64 rng( 6 );
            std::uniform_int_distribution<int> k( -2, 2 );
            for ( auto& q : p )
            {
                q[ 0 ] = q[ 0 ] + k( rng ) * 0x1p-50;
                q[ 1 ] = q[ 1 ] + k( rng ) * 0x1p-50;
            }
            expect_valid( build_ok( p ), check_level::global );
        }

        TEST( Delaunay, LargerRandomLocalCheck )
        {
            const auto tr = build_ok( random_points( 20000, 7 ) );
            expect_valid( tr, check_level::local );
            EXPECT_GT( tr.finite_tetrahedra().size(), 6u * 20000u - 1000u );
        }

        TEST( Delaunay, LargerLatticeLocalCheck )
        {
            expect_valid( build_ok( lattice( 12 ) ), check_level::local );
        }

        // Inserts a + t (b - a) without constraints; invalid_index if that is not possible.
        index_t insert_between( triangulation& tr, index_t a, index_t b, double t )
        {
            point_editor points( tr );
            const index_t p = points.add_on_segment( { a, b }, t );
            if ( p == invalid_index ) return p;
            std::vector<index_t> star;
            tr.star( a, star );
            const auto no_constraint = []( const std::array<index_t, 3>& )
            {
                return false;
            };
            const auto cavity = delaunay::find_cavity( tr, p, star.front(), no_constraint );
            if ( cavity && tr.commit_cavity( p, *cavity ) ) return p;
            points.remove_last();
            return invalid_index;
        }

        // The perturbation depends only on the ids, so implicit midpoints must give the
        // same result as explicit ones.
        TEST( DelaunaySteiner, ImplicitMidpointsMatchExplicitCoordinates )
        {
            const int n = 4;
            const auto base = lattice( n );
            constexpr int n_side = 4;
            auto id = []( int i, int j, int k )
            {
                return static_cast<index_t>( ( i * n_side + j ) * n_side + k );
            };
            std::vector<std::array<index_t, 2>> edges;
            for ( int i = 0; i < n; ++i )
                for ( int j = 0; j < n; ++j )
                    for ( int k = 0; k < n; ++k )
                    {
                        if ( i + 1 < n ) edges.push_back( { id( i, j, k ), id( i + 1, j, k ) } );
                        if ( j + 1 < n ) edges.push_back( { id( i, j, k ), id( i, j + 1, k ) } );
                        if ( k + 1 < n ) edges.push_back( { id( i, j, k ), id( i, j, k + 1 ) } );
                    }
            std::vector<point3d> all = base;
            for ( const auto& e : edges )
            {
                const point3d& a = base[ e[ 0 ] ];
                const point3d& b = base[ e[ 1 ] ];
                all.push_back( { ( a[ 0 ] + b[ 0 ] ) / 2, ( a[ 1 ] + b[ 1 ] ) / 2, ( a[ 2 ] + b[ 2 ] ) / 2 } );
            }
            const auto explicit_tr = build_ok( all );
            expect_valid( explicit_tr, check_level::local );

            auto tr = build_ok( base );
            for ( std::size_t i = 0; i < edges.size(); ++i )
            {
                ASSERT_EQ( insert_between( tr, edges[ i ][ 0 ], edges[ i ][ 1 ], 0.5 ), base.size() + i );
            }
            expect_valid( tr, check_level::global );
            EXPECT_EQ( tet_set( tr ), tet_set( explicit_tr ) );
        }

        TEST( DelaunaySteiner, RandomImplicitPointsGlobalCheck )
        {
            const auto p = random_points( 70, 8 );
            auto tr = build_ok( p );
            std::mt19937_64 rng( 9 );
            std::uniform_int_distribution<index_t> pick( 0, 69 );
            std::uniform_real_distribution<double> u( 0.0, 1.0 );
            for ( int i = 0; i < 70; ++i )
            {
                const index_t a = pick( rng ), b = pick( rng );
                if ( a == b ) continue;
                ASSERT_NE( insert_between( tr, a, b, geometry::quantize_lnc_parameter( u( rng ) ) ), invalid_index );
            }
            expect_valid( tr, check_level::global );
            EXPECT_GT( tr.store().size(), 120u );
        }

        TEST( DelaunaySteiner, SteinerOnHullEdgesAndFaces )
        {
            // On the hull.
            std::vector<point3d> cube;
            for ( int i = 0; i < 8; ++i )
                cube.push_back( { double( i & 1 ), double( ( i >> 1 ) & 1 ), double( ( i >> 2 ) & 1 ) } );
            auto tr = build_ok( cube );
            const index_t edges[][ 2 ] = { { 0, 1 }, { 0, 2 }, { 0, 4 }, { 3, 7 }, { 5, 7 },
                                           { 6, 7 }, { 0, 3 }, { 0, 5 }, { 0, 6 }, { 0, 7 } };
            for ( const auto& e : edges )
            {
                for ( double t : { 0.25, 0.5, 0.75 } )
                    ASSERT_NE( insert_between( tr, e[ 0 ], e[ 1 ], t ), invalid_index );
            }
            expect_valid( tr, check_level::global );
        }

        TEST( DelaunaySteiner, PointsThatCannotBeInserted )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 2, 0, 0 }, { 1, 0, 0 }, { 0, 2, 0 },
                                          { 0, 0, 2 }, { 1, 1, 1 }, { 0, 0, 0 } };
            auto tr = build_ok( p );
            const auto before = tet_set( tr );
            EXPECT_EQ( insert_between( tr, 0, 1, 0.5 ), invalid_index );     // == point 2
            EXPECT_EQ( insert_between( tr, 0, 6, 0.5 ), invalid_index );     // equal ends
            EXPECT_EQ( insert_between( tr, 0, 1, 1.0 / 3 ), invalid_index ); // not a valid parameter
            const index_t v = insert_between( tr, 0, 3, 0.5 );
            ASSERT_NE( v, invalid_index );
            EXPECT_EQ( insert_between( tr, 0, v, 0.5 ), invalid_index ); // an end that is not explicit
            EXPECT_NE( tet_set( tr ), before );
            expect_valid( tr, check_level::global );
        }
    } // namespace
} // namespace tetramesh::delaunay
