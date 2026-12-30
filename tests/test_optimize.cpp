#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

#include <set>
#include <utility>

namespace tetramesh
{
    namespace
    {
        generate_result generate_ok( const test::mesh& m, const generate_options& o )
        {
            auto r = generate( m.view(), o );
            EXPECT_TRUE( r ) << ( r ? "" : r.error().message );
            if ( !r ) return {};
            const auto v = validate_mesh( r.value().mesh, m.view() );
            EXPECT_TRUE( v.is_valid() ) << ( v.issues.empty() ? "" : v.issues.front().detail );
            return std::move( r ).value();
        }

        generate_options options( bool refine, double h, bool optimize )
        {
            generate_options o;
            if ( refine ) o.refinement.emplace().size.global_size = h;
            if ( optimize ) o.optimization.emplace();
            o.merge_coplanar_facets = false;
            return o;
        }

        TEST( Optimize, RemovesSliversOfARefinedCubeAndKeepsTargets )
        {
            const auto m = test::box_mesh();
            const auto before = generate_ok( m, options( true, 0.2, false ) );
            const auto after = generate_ok( m, options( true, 0.2, true ) );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            t.min_dihedral_deg = 10.0;
            const auto qb = analyze( before.mesh, t );
            const auto qa = analyze( after.mesh, t );
            EXPECT_GT( qb.min_dihedral_violations, 0u ); // refinement leaves slivers
            EXPECT_EQ( qa.min_dihedral_violations, 0u );
            EXPECT_GT( qa.min_dihedral_deg.min, 15.0 );
            EXPECT_EQ( qa.radius_edge_violations, 0u );
            size_field f;
            f.global_size = 0.2;
            EXPECT_EQ( analyze_size( after.mesh, f ).oversized, 0u );
            EXPECT_NEAR( qa.total_volume, 1.0, 1e-12 );
            const auto& st = after.statistics;
            EXPECT_GT( st.optimization.edge_removals, 0u );
            EXPECT_GT( st.optimization.smoothed, 0u );
            EXPECT_NEAR( st.optimization.min_dihedral_before, qb.min_dihedral_deg.min, 1e-9 );
            EXPECT_NEAR( st.optimization.min_dihedral_after, qa.min_dihedral_deg.min, 1e-9 );
            const auto c = compare( qb, qa );
            EXPECT_GT( c.worst_min_dihedral_deg.difference(), 15.0 );
            EXPECT_LT( c.violating_tetrahedra.after, c.violating_tetrahedra.before );
        }

        TEST( Optimize, KeepsRegionsInterfacesAndUnmetTargetsDoNotGrow )
        {
            const auto m = test::uv_sphere_mesh( 8, 16 );
            const auto before = generate_ok( m, options( true, 0.3, false ) );
            const auto after = generate_ok( m, options( true, 0.3, true ) );
            size_field f;
            f.global_size = 0.3;
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            EXPECT_LE( analyze_size( after.mesh, f ).oversized, analyze_size( before.mesh, f ).oversized );
            EXPECT_LE( analyze( after.mesh, t ).radius_edge_violations,
                       analyze( before.mesh, t ).radius_edge_violations );
            EXPECT_GE( analyze( after.mesh, {} ).min_dihedral_deg.min,
                       analyze( before.mesh, {} ).min_dihedral_deg.min );

            const auto slabs = test::stacked_slabs_mesh( 73, 4 );
            const auto sb = generate_ok( slabs, options( false, 0, false ) );
            const auto sa = generate_ok( slabs, options( false, 0, true ) );
            EXPECT_EQ(
                std::set<std::int32_t>( sb.mesh.tetrahedron_regions.begin(), sb.mesh.tetrahedron_regions.end() ),
                std::set<std::int32_t>( sa.mesh.tetrahedron_regions.begin(), sa.mesh.tetrahedron_regions.end() ) );
            EXPECT_NEAR( analyze( sa.mesh, {} ).total_volume, analyze( sb.mesh, {} ).total_volume,
                         1e-12 * analyze( sb.mesh, {} ).total_volume );
            auto flips_only = options( false, 0, true );
            flips_only.optimization->boundary_smoothing = false;
            flips_only.optimization->insertion = false;
            EXPECT_EQ( generate_ok( slabs, flips_only ).statistics.optimization.smoothed, 0u );
        }

        TEST( Optimize, InterfacesSurviveAfterRefinement )
        {
            // Faces between two regions must stay.
            const auto m = test::stacked_slabs_mesh( 73, 4 );
            auto o = options( true, 0, true );
            o.refinement->max_points = 1500;
            const auto before = generate_ok( m,
                                             [ & ]
                                             {
                                                 auto b = o;
                                                 b.optimization.reset();
                                                 return b;
                                             }() );
            const auto after = generate_ok( m, o );
            EXPECT_GT( after.statistics.optimization.edge_removals, 0u );
            EXPECT_NEAR( analyze( after.mesh, {} ).total_volume, analyze( before.mesh, {} ).total_volume,
                         1e-12 * analyze( before.mesh, {} ).total_volume );
        }

        TEST( Optimize, InputPointsDoNotMove )
        {
            const auto m = test::hollow_box_mesh();
            const auto r = generate_ok( m, options( true, 0.5, true ) );
            for ( std::size_t i = 0; i < m.coords.size(); ++i ) EXPECT_EQ( r.mesh.coordinates[ i ], m.coords[ i ] );
        }

        TEST( Optimize, InvalidThresholdIsRejected )
        {
            auto o = options( false, 0, true );
            o.optimization->min_dihedral_deg = 120;
            const auto r = generate( test::box_mesh().view(), o );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::invalid_input );
            EXPECT_EQ( r.error().stage, failure_stage::input_validation );
        }

        std::size_t below( const tet_mesh& m, double deg )
        {
            std::size_t n = 0;
            for ( const auto& q : evaluate_tetrahedra( m ) ) n += q.min_dihedral_deg < deg ? 1 : 0;
            return n;
        }

        TEST( Optimize, BoundaryPointsMoveAlongTheSurface )
        {
            const auto m = test::star_prism_mesh( 12 );
            auto plain = options( true, 0.2, true );
            plain.optimization->boundary_smoothing = false;
            plain.optimization->insertion = false;
            const auto a = generate_ok( m, plain ); // the output is validated
            const auto b = generate_ok( m, options( true, 0.2, true ) );
            EXPECT_EQ( a.statistics.optimization.boundary_smoothed, 0u );
            EXPECT_GT( b.statistics.optimization.boundary_smoothed, 0u );
            EXPECT_LT( 2 * below( b.mesh, 10 ), below( a.mesh, 10 ) );
            EXPECT_GE( analyze( b.mesh, {} ).min_dihedral_deg.min, analyze( a.mesh, {} ).min_dihedral_deg.min );
            // Still inside their segment or triangle.
            for ( const auto& s : b.mesh.steiner_points )
            {
                if ( s.kind == steiner_kind::interior ) continue;
                EXPECT_GT( s.t, 0.0 );
                EXPECT_LT( s.t + ( s.kind == steiner_kind::facet ? s.s : 0.0 ), 1.0 );
            }
        }

        TEST( Optimize, InsertionBreaksFlatSurfaceTetrahedra )
        {
            const auto m = test::uv_sphere_mesh( 12, 24 );
            auto plain = options( false, 0, true );
            plain.optimization->boundary_smoothing = false;
            plain.optimization->insertion = false;
            auto inserting = plain;
            inserting.optimization->insertion = true;
            const auto a = generate_ok( m, plain );
            const auto b = generate_ok( m, inserting );
            EXPECT_EQ( a.statistics.optimization.insertions, 0u );
            EXPECT_GT( b.statistics.optimization.insertions, 0u );
            EXPECT_LT( 8 * below( b.mesh, 5 ), below( a.mesh, 5 ) );
            EXPECT_GT( analyze( b.mesh, {} ).min_dihedral_deg.min, analyze( a.mesh, {} ).min_dihedral_deg.min );
        }

        // Tetrahedra with all vertices on narrow triangles with almost no fold between them are flat.
        TEST( Optimize, NoTetrahedraLieOnAlmostFlatParts )
        {
            generate_options o;
            o.optimization.emplace();
            size_field& size = o.refinement.emplace().size;
            const auto flat = [ & ]( int rings, int segments, double c )
            {
                return below( generate_ok( test::ellipsoid_mesh( rings, segments, 1, 0.8, c ), o ).mesh, 1 );
            };
            // The points that keep the size are few.
            size.global_size = 0.2;
            EXPECT_EQ( flat( 12, 48, 0.5 ), 0u );
            size.global_size = 0.15;
            EXPECT_EQ( flat( 16, 48, 0.8 ), 0u );
            // Small sizes at a pole, where many narrow triangles meet.
            size.global_size = 0.25;
            size.gradation = 0.3;
            for ( const auto& [ segments, c ] : { std::pair{ 64, 0.5 }, { 64, 0.8 }, { 90, 0.8 } } )
            {
                size.balls = { { { 0, 0, c }, 0.15, 0.0625 } };
                EXPECT_EQ( flat( 14, segments, c ), 0u ) << segments << ' ' << c;
            }
        }

        TEST( Optimize, FlatTetrahedraMayCostRadiusEdgeRatio )
        {
            // At the narrow triangles of the surface, most of what could replace a flat tetrahedron
            // is above the limit of 2. Without the rule, more of them are left.
            std::size_t flat = 0;
            for ( const int rings : { 24, 32 } )
                for ( const double h : { 0.0, 0.3 } )
                {
                    const auto m = test::ellipsoid_mesh( rings, 2 * rings, 1, 0.5, 0.2 );
                    flat += below( generate_ok( m, options( true, h, true ) ).mesh, 10 );
                }
            EXPECT_LT( flat, 710u );
        }
    } // namespace
} // namespace tetramesh
