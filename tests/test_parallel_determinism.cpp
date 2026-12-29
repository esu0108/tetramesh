// Results must not depend on the number of threads.

#include "meshes.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/spatial/insertion_order.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <random>
#include <vector>

namespace tetramesh
{
    namespace
    {
        generate_options options( unsigned threads, double h = 0.15 )
        {
            generate_options o;
            o.refinement.emplace();
            o.refinement->size.global_size = h;
            o.optimization.emplace();
            o.merge_coplanar_facets = true;
            o.threads = threads;
            return o;
        }

        void expect_same_mesh( const generate_result& x, const generate_result& y )
        {
            const tet_mesh& a = x.mesh;
            const tet_mesh& b = y.mesh;
            EXPECT_EQ( a.coordinates, b.coordinates );
            EXPECT_EQ( a.tetrahedra, b.tetrahedra );
            EXPECT_EQ( a.tetrahedron_regions, b.tetrahedron_regions );
            EXPECT_EQ( a.neighbors, b.neighbors );
            EXPECT_EQ( a.boundary_triangles, b.boundary_triangles );
            EXPECT_EQ( a.boundary_triangle_sources, b.boundary_triangle_sources );
            EXPECT_EQ( x.statistics.rounding.inverted_after, y.statistics.rounding.inverted_after );
        }

        TEST( ParallelDeterminism, GenerateGivesTheSameMeshForEveryThreadCount )
        {
            for ( const auto& m : { test::uv_sphere_mesh( 8, 16 ), test::star_prism_mesh( 10 ), test::box_mesh() } )
            {
                const auto ref = generate( m.view(), options( 1, 0.3 ) );
                ASSERT_TRUE( ref );
                for ( unsigned threads : { 2u, 4u } )
                {
                    const auto r = generate( m.view(), options( threads, 0.3 ) );
                    ASSERT_TRUE( r );
                    expect_same_mesh( r.value(), ref.value() );
                }
            }
        }

        TEST( ParallelDeterminism, AnalyzeGivesTheSameReport )
        {
            const auto mesh = generate( test::uv_sphere_mesh( 12, 24 ).view(), options( 1 ) ).value();
            quality_targets t;
            t.max_radius_edge_ratio = 1.5;
            t.min_dihedral_deg = 25;
            const auto ref = analyze( mesh.mesh, t, 1 );
            for ( unsigned threads : { 2u, 4u, 8u } )
            {
                const auto r = analyze( mesh.mesh, t, threads );
                EXPECT_EQ( r.tetrahedra, ref.tetrahedra );
                EXPECT_EQ( r.min_dihedral_deg.mean, ref.min_dihedral_deg.mean );
                EXPECT_EQ( r.min_dihedral_deg.argmin, ref.min_dihedral_deg.argmin );
                EXPECT_EQ( r.total_volume, ref.total_volume );
                EXPECT_EQ( r.dihedral_histogram, ref.dihedral_histogram );
                EXPECT_EQ( r.radius_ratio_histogram, ref.radius_ratio_histogram );
                EXPECT_EQ( r.violating, ref.violating );
                EXPECT_EQ( r.slivers, ref.slivers );
            }
        }

        TEST( ParallelDeterminism, ValidationReportsTheSameIssuesInTheSameOrder )
        {
            const auto m = test::uv_sphere_mesh( 12, 24 );
            auto mesh = generate( m.view(), options( 1 ) ).value();
            // An inverted tetrahedron, a wrong neighbor and an overlapping face.
            std::swap( mesh.mesh.tetrahedra[ 4 * 10 ], mesh.mesh.tetrahedra[ 4 * 10 + 1 ] );
            std::swap( mesh.mesh.tetrahedra[ 4 * 5000 ], mesh.mesh.tetrahedra[ 4 * 5000 + 1 ] );
            const auto ref = validate_mesh( mesh.mesh, m.view(), 1 );
            ASSERT_FALSE( ref.is_valid() );
            // In the order of the tetrahedra.
            ASSERT_EQ( ref.issues.size(), 2u );
            EXPECT_EQ( ref.issues[ 0 ].element, 10u );
            EXPECT_EQ( ref.issues[ 1 ].element, 5000u );
            for ( unsigned threads : { 2u, 4u, 8u } )
            {
                const auto r = validate_mesh( mesh.mesh, m.view(), threads );
                ASSERT_EQ( r.issue_count, ref.issue_count ) << threads;
                ASSERT_EQ( r.issues.size(), ref.issues.size() );
                for ( std::size_t i = 0; i < r.issues.size(); ++i )
                {
                    EXPECT_EQ( r.issues[ i ].kind, ref.issues[ i ].kind );
                    EXPECT_EQ( r.issues[ i ].element, ref.issues[ i ].element );
                    EXPECT_EQ( r.issues[ i ].detail, ref.issues[ i ].detail );
                }
            }
            // A wrong neighbor only.
            auto mesh2 = generate( m.view(), options( 1 ) ).value();
            mesh2.mesh.neighbors[ 4 * 7 ] = mesh2.mesh.neighbors[ 4 * 7 ] == 0 ? 1 : 0;
            mesh2.mesh.neighbors[ 4 * 3000 + 2 ] = invalid_index;
            const auto ref2 = validate_mesh( mesh2.mesh, m.view(), 1 );
            ASSERT_FALSE( ref2.is_valid() );
            for ( unsigned threads : { 2u, 4u } )
            {
                const auto r = validate_mesh( mesh2.mesh, m.view(), threads );
                ASSERT_EQ( r.issues.size(), ref2.issues.size() );
                for ( std::size_t i = 0; i < r.issues.size(); ++i )
                    EXPECT_EQ( r.issues[ i ].element, ref2.issues[ i ].element );
            }
        }

        // Sequential reference.
        std::vector<index_t> sequential_brio( const std::vector<geometry::point3d>& points, std::uint64_t seed )
        {
            const std::size_t n = points.size();
            geometry::bounding_box box;
            for ( const auto& p : points ) box.include( p );
            std::uint64_t state = seed;
            auto next = [ & ]
            {
                state += 0x9E3779B97F4A7C15ull;
                std::uint64_t z = state;
                z = ( z ^ ( z >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
                z = ( z ^ ( z >> 27 ) ) * 0x94D049BB133111EBull;
                return z ^ ( z >> 31 );
            };
            struct key
            {
                int round;
                std::uint64_t morton;
                index_t index;
            };
            std::vector<key> keys( n );
            for ( std::size_t i = 0; i < n; ++i )
            {
                int r = 0;
                std::uint64_t bits = next();
                while ( ( bits & 1u ) == 0u && r < 62 )
                {
                    ++r;
                    bits >>= 1;
                }
                keys[ i ] = { r, spatial::morton_code( points[ i ], box ), static_cast<index_t>( i ) };
            }
            std::sort( keys.begin(), keys.end(),
                       []( const key& a, const key& b )
                       {
                           if ( a.round != b.round ) return a.round > b.round;
                           if ( a.morton != b.morton ) return a.morton < b.morton;
                           return a.index < b.index;
                       } );
            std::vector<index_t> order;
            for ( const auto& k : keys ) order.push_back( k.index );
            return order;
        }

        TEST( ParallelDeterminism, BrioOrderEqualsTheSequentialAlgorithm )
        {
            std::mt19937_64 rng( 11 );
            std::uniform_real_distribution<double> u( -5.0, 5.0 );
            std::vector<geometry::point3d> p( 200000 );
            for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
            const auto ref = sequential_brio( p, 0x7E55E7A0ull );
            for ( unsigned threads : { 1u, 2u, 4u } )
                EXPECT_EQ( spatial::brio_order( p, 0x7E55E7A0ull, threads ), ref ) << threads;
        }

        TEST( ParallelDeterminism, CheckOfATriangulation )
        {
            std::mt19937_64 rng( 3 );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            std::vector<geometry::point3d> p( 30000 );
            for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
            auto tr = delaunay::triangulation::build( p ).value();
            const auto ok1 = delaunay::check_triangulation( tr, delaunay::check_level::local, 1 );
            const auto ok4 = delaunay::check_triangulation( tr, delaunay::check_level::local, 4 );
            ASSERT_TRUE( ok1.ok );
            ASSERT_TRUE( ok4.ok );
            EXPECT_EQ( ok1.finite_tetrahedra, ok4.finite_tetrahedra );
            EXPECT_EQ( ok1.ghost_tetrahedra, ok4.ghost_tetrahedra );
            EXPECT_EQ( ok1.vertices, ok4.vertices );

            // Holes around many points: the hull is not convex in many places.
            std::vector<std::array<index_t, 4>> rest;
            for ( const auto& v : tr.finite_tetrahedra() )
                if ( std::ranges::min( v ) >= 1000 ) rest.push_back( v );
            const auto holes = delaunay::triangulation::from_tetrahedra( geometry::point_store( p ), rest ).value();
            const auto bad1 = delaunay::check_triangulation( holes, delaunay::check_level::local, 1 );
            const auto bad4 = delaunay::check_triangulation( holes, delaunay::check_level::local, 4 );
            EXPECT_FALSE( bad1.ok );
            EXPECT_FALSE( bad4.ok );
            EXPECT_EQ( bad1.message, bad4.message );
        }
    } // namespace
} // namespace tetramesh
