#include "meshes.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <set>
#include <vector>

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

        double total_volume( const tet_mesh& m )
        {
            double s = 0;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
            {
                const point a = vertex( m, m.tetrahedra[ 4 * t ] ), b = vertex( m, m.tetrahedra[ 4 * t + 1 ] ),
                            c = vertex( m, m.tetrahedra[ 4 * t + 2 ] ), d = vertex( m, m.tetrahedra[ 4 * t + 3 ] );
                const double u[ 3 ] = { b[ 0 ] - a[ 0 ], b[ 1 ] - a[ 1 ], b[ 2 ] - a[ 2 ] };
                const double v[ 3 ] = { c[ 0 ] - a[ 0 ], c[ 1 ] - a[ 1 ], c[ 2 ] - a[ 2 ] };
                const double w[ 3 ] = { d[ 0 ] - a[ 0 ], d[ 1 ] - a[ 1 ], d[ 2 ] - a[ 2 ] };
                s += ( u[ 0 ] * ( v[ 1 ] * w[ 2 ] - v[ 2 ] * w[ 1 ] ) - u[ 1 ] * ( v[ 0 ] * w[ 2 ] - v[ 2 ] * w[ 0 ] ) +
                       u[ 2 ] * ( v[ 0 ] * w[ 1 ] - v[ 1 ] * w[ 0 ] ) ) /
                     6.0;
            }
            return s;
        }

        // By their coordinates, independent of the numbering.
        template <class Pred>
        std::set<std::array<point, 4>> tetrahedra_where( const tet_mesh& m, Pred keep )
        {
            std::set<std::array<point, 4>> out;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
            {
                if ( !keep( centroid( m, t ) ) ) continue;
                std::array<point, 4> q{};
                for ( std::size_t i = 0; i < 4; ++i ) q[ i ] = vertex( m, m.tetrahedra[ 4 * t + i ] );
                std::sort( q.begin(), q.end() );
                out.insert( q );
            }
            return out;
        }

        generate_options fine( double h, bool merge = true )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.optimization.enabled = true;
            o.merge_coplanar_facets = merge;
            o.threads = 2;
            return o;
        }

        std::size_t removed( const coarsen_mesh_result& m )
        {
            const auto& s = m.statistics;
            return s.coarsening.removed_interior + s.coarsening.removed_facet + s.coarsening.removed_segment;
        }

        TEST( Coarsen, ReachesTheTargetSizeAndKeepsTheBoundary )
        {
            // About as many tetrahedra as a mesh generated with h = 0.5.
            const auto m = test::hollow_box_mesh();
            const auto g = generate( m.view(), fine( 0.2 ) );
            ASSERT_TRUE( g ) << g.error().message;
            coarsen_options c;
            c.size.global_size = 0.5;
            c.threads = 2;
            const auto r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( r ) << r.error().message;
            const tet_mesh& out = r.value().mesh;
            EXPECT_TRUE( validate_mesh( out, m.view() ).is_valid() );
            const auto direct = generate( m.view(), fine( 0.5 ) );
            ASSERT_TRUE( direct );
            const std::size_t n_fine = g.value().mesh.tetrahedra.size() / 4, n_out = out.tetrahedra.size() / 4,
                              n_direct = direct.value().mesh.tetrahedra.size() / 4;
            EXPECT_LT( 4 * n_out, n_fine );
            EXPECT_LT( n_out, 2 * n_direct );
            EXPECT_GT( r.value().statistics.coarsening.removed_interior, 0u );
            EXPECT_GT( r.value().statistics.coarsening.removed_facet, 0u );
            size_field h;
            h.global_size = 0.5;
            EXPECT_EQ( analyze_size( out, h ).oversized, 0u );
            quality_targets q;
            q.max_radius_edge_ratio = 2.0;
            EXPECT_EQ( analyze( out, q ).radius_edge_violations, 0u );
            EXPECT_NEAR( total_volume( out ), 26.0, 1e-9 );
            ASSERT_EQ( out.input_vertex_count, m.vertex_count() );
            for ( std::size_t i = 0; i < m.coords.size(); ++i ) EXPECT_EQ( out.coordinates[ i ], m.coords[ i ] );
            ASSERT_EQ( r.value().parent_tetrahedra.size(), n_out );
            for ( const index_t p : r.value().parent_tetrahedra ) EXPECT_LT( p, n_fine );
        }

        TEST( Coarsen, KeepsSmallPartsFine )
        {
            const auto m = test::box_mesh();
            coarsen_options c;
            c.size.global_size = 0.5;
            c.size.balls = { { { 0.5, 0.5, 0.5 }, 0.02, 0.05 } };
            generate_options o = fine( 0.2 );
            o.refinement.size.balls = c.size.balls;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            const auto r = coarsen_mesh( g->mesh, m.view(), c );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_LT( r->statistics.tetrahedra, g->statistics.tetrahedra );
            EXPECT_EQ( analyze_size( r->mesh, c.size ).oversized, 0u );
        }

        TEST( Coarsen, CurvedSurfaceAndUnmergedFacets )
        {
            // Without merged facets: points move only along the input triangles and
            // edges.
            const auto m = test::uv_sphere_mesh( 10, 20 );
            const auto g = generate( m.view(), fine( 0.12, false ) );
            ASSERT_TRUE( g ) << g.error().message;
            coarsen_options c;
            c.size.global_size = 0.4;
            c.threads = 2;
            const auto r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_TRUE( validate_mesh( r.value().mesh, m.view() ).is_valid() );
            EXPECT_LT( 2 * r.value().mesh.tetrahedra.size(), g.value().mesh.tetrahedra.size() );
            EXPECT_GT( r.value().statistics.coarsening.removed_segment + r.value().statistics.coarsening.removed_facet,
                       0u );
            EXPECT_NEAR( total_volume( r.value().mesh ), total_volume( g.value().mesh ), 1e-9 );
        }

        TEST( Coarsen, InputPointsStay )
        {
            // The centers of the caps are input points inside a coplanar group.
            const auto m = test::cylinder_mesh( 24, 1.0, 1.0 );
            const auto g = generate( m.view(), fine( 0.12 ) );
            ASSERT_TRUE( g ) << g.error().message;
            coarsen_options c;
            c.size.global_size = 0.6;
            c.threads = 2;
            const auto r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_GT( removed( r.value() ), 0u );
            EXPECT_TRUE( validate_mesh( r.value().mesh, m.view() ).is_valid() );
            std::vector<char> used( r.value().mesh.coordinates.size() / 3, 0 );
            for ( const index_t v : r.value().mesh.tetrahedra ) used[ v ] = 1;
            for ( index_t v = 0; v < m.vertex_count(); ++v ) EXPECT_TRUE( used[ v ] ) << "input point " << v;
        }

        TEST( Coarsen, ElementSizesCoarsenOnlyWhereAsked )
        {
            // Only the part right of x = 1.5; the far part must stay the same.
            const auto m = test::hollow_box_mesh();
            const auto g = generate( m.view(), fine( 0.25 ) );
            ASSERT_TRUE( g ) << g.error().message;
            std::vector<double> sizes( g.value().mesh.tetrahedra.size() / 4, 0.0 );
            for ( std::size_t t = 0; t < sizes.size(); ++t )
                if ( centroid( g.value().mesh, t )[ 0 ] > 1.5 ) sizes[ t ] = 0.6;
            coarsen_options c;
            c.element_sizes = sizes;
            c.optimization.enabled = false;
            c.threads = 2;
            const auto r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_GT( removed( r.value() ), 0u );
            const auto left = []( const point& p )
            {
                return p[ 0 ] < 1.0;
            };
            EXPECT_EQ( tetrahedra_where( r.value().mesh, left ), tetrahedra_where( g.value().mesh, left ) );
            const auto right = []( const point& p )
            {
                return p[ 0 ] > 2.0;
            };
            EXPECT_LT( 2 * tetrahedra_where( r.value().mesh, right ).size(),
                       tetrahedra_where( g.value().mesh, right ).size() );
        }

        TEST( Coarsen, ThenRefineAgainAndThreadCount )
        {
            const auto m = test::star_prism_mesh();
            const auto g = generate( m.view(), fine( 0.15 ) );
            ASSERT_TRUE( g ) << g.error().message;
            coarsen_options c;
            c.size.global_size = 0.4;
            c.threads = 1;
            const auto one = coarsen_mesh( g.value().mesh, m.view(), c );
            c.threads = 3;
            const auto three = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( one ) << one.error().message;
            ASSERT_TRUE( three );
            EXPECT_EQ( one.value().mesh.coordinates, three.value().mesh.coordinates );
            EXPECT_EQ( one.value().mesh.tetrahedra, three.value().mesh.tetrahedra );
            EXPECT_GT( one.value().statistics.coarsening.parallel_rounds, 0u ); // the rounds were used
            adapt_options a;
            a.refinement.size.global_size = 0.15;
            a.threads = 2;
            const auto again = refine_mesh( one.value().mesh, m.view(), a );
            ASSERT_TRUE( again ) << again.error().message;
            EXPECT_GT( again.value().mesh.tetrahedra.size(), one.value().mesh.tetrahedra.size() );
            c.size.global_size = 0.8;
            const auto twice = coarsen_mesh( one.value().mesh, m.view(), c );
            ASSERT_TRUE( twice ) << twice.error().message;
            EXPECT_LT( twice.value().mesh.tetrahedra.size(), one.value().mesh.tetrahedra.size() );
        }

        TEST( Coarsen, NothingToDoAndBadOptions )
        {
            const auto m = test::box_mesh();
            const auto g = generate( m.view(), fine( 0.3 ) );
            ASSERT_TRUE( g ) << g.error().message;
            // No size: nothing changes.
            coarsen_options c;
            c.optimization.enabled = false;
            const auto same = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_TRUE( same ) << same.error().message;
            EXPECT_EQ( removed( same.value() ), 0u );
            EXPECT_EQ( same.value().mesh.tetrahedra.size(), g.value().mesh.tetrahedra.size() );
            c.size.global_size = 1.0;
            for ( const double ratio : { 0.0, 1.0, -0.5 } )
            {
                c.min_edge_ratio = ratio;
                const auto r = coarsen_mesh( g.value().mesh, m.view(), c );
                ASSERT_FALSE( r );
                EXPECT_EQ( r.error().code, error_code::invalid_input );
            }
            c.min_edge_ratio = 0.5;
            const std::vector<double> sizes( 3, 1.0 );
            c.element_sizes = sizes;
            auto r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            c.element_sizes = {};
            c.min_dihedral_deg = 100;
            r = coarsen_mesh( g.value().mesh, m.view(), c );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            // A mesh of another input.
            c.min_dihedral_deg = 5;
            const auto other = test::box_mesh( 0, 0, 0, 2, 1, 1 );
            r = coarsen_mesh( g.value().mesh, other.view(), c );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
        }
    } // namespace
} // namespace tetramesh
