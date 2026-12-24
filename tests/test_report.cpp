#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>

#include <gtest/gtest.h>

namespace tetramesh
{
    namespace
    {
        generate_options options( double h, double ratio, double min_dihedral, std::size_t max_points = 0 )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.refinement.max_radius_edge_ratio = ratio;
            o.refinement.max_points = max_points;
            o.optimization.enabled = min_dihedral > 0;
            o.optimization.min_dihedral_deg = min_dihedral;
            o.merge_coplanar_facets = false;
            return o;
        }

        std::size_t total( const unmet_report& r )
        {
            std::size_t s = 0;
            for ( std::size_t c : r.by_cause ) s += c;
            return s;
        }

        TEST( Report, AllMetOnARefinedCube )
        {
            const auto o = options( 0.2, 2.0, 10 );
            const auto m = generate( test::box_mesh().view(), o ).value();
            const auto r = report_unmet( m.mesh, o, m.statistics.refinement );
            EXPECT_TRUE( r.all_met );
            EXPECT_TRUE( r.tetrahedra.empty() );
            EXPECT_GT( m.statistics.refinement.feature_floor, 0.0 );
        }

        TEST( Report, CountsAgreeWithAnalyze )
        {
            const auto o = options( 0.3, 2.0, 20 );
            const auto m = generate( test::uv_sphere_mesh( 8, 16 ).view(), o ).value();
            const auto r = report_unmet( m.mesh, o, m.statistics.refinement );
            quality_targets t;
            t.max_radius_edge_ratio = 2.0;
            t.min_dihedral_deg = 20;
            const auto q = analyze( m.mesh, t );
            EXPECT_EQ( r.radius_edge_violations, q.radius_edge_violations );
            EXPECT_EQ( r.dihedral_violations, q.min_dihedral_violations );
            EXPECT_EQ( r.size_violations, analyze_size( m.mesh, o.refinement.size ).oversized );
            EXPECT_FALSE( r.all_met );
            EXPECT_EQ( total( r ), r.tetrahedra.size() ); // fewer than 1000 here
            for ( const auto& u : r.tetrahedra ) EXPECT_TRUE( u.radius_edge || u.size || u.dihedral );
        }

        TEST( Report, BudgetIsTheCause )
        {
            const auto o = options( 0.05, 2.0, 0, 20 );
            const auto m = generate( test::box_mesh().view(), o ).value();
            const auto r = report_unmet( m.mesh, o, m.statistics.refinement );
            EXPECT_GT( r.size_violations, 0u );
            EXPECT_EQ( r.by_cause[ static_cast<std::size_t>( unmet_cause::budget_exhausted ) ], total( r ) );
        }

        TEST( Report, SmallAnglesReportTheAcuteInputAngle )
        {
            // Acute tips.
            const auto o = options( 0, 2.0, 0 );
            const auto m = generate( test::star_prism_mesh( 200 ).view(), o ).value();
            const auto r = report_unmet( m.mesh, o, m.statistics.refinement );
            EXPECT_GT( r.radius_edge_violations, 0u );
            EXPECT_FALSE( m.mesh.diagnostics.protected_vertices.empty() );
            EXPECT_EQ( m.mesh.diagnostics.protected_vertices.size(), m.mesh.diagnostics.protected_radii.size() );
            EXPECT_GT( r.by_cause[ static_cast<std::size_t>( unmet_cause::acute_input_angle ) ], 0u );
        }

        // A capsule set by hand that covers the whole cube.
        TEST( Report, SegmentProtectionCapsulesAreAcuteInputAngles )
        {
            const auto o = options( 0.4, 2.0, 0 );
            auto m = generate( test::box_mesh().view(), o ).value();
            ASSERT_TRUE( m.mesh.diagnostics.protected_vertices.empty() );
            ASSERT_TRUE( m.mesh.diagnostics.protected_segments.empty() );
            const auto strict = options( 0.1, 2.0, 0 );
            const auto before = report_unmet( m.mesh, strict, m.statistics.refinement );
            ASSERT_GT( before.size_violations, 0u );
            EXPECT_EQ( before.by_cause[ static_cast<std::size_t>( unmet_cause::acute_input_angle ) ], 0u );
            m.mesh.diagnostics.protected_segments = { 0, 1 }; // an edge of the cube
            m.mesh.diagnostics.protected_segment_radii = { 2.0 };
            const auto after = report_unmet( m.mesh, strict, m.statistics.refinement );
            EXPECT_EQ( after.by_cause[ static_cast<std::size_t>( unmet_cause::acute_input_angle ) ], total( after ) );
        }

        TEST( Report, BoundaryOnlyWithoutRefinement )
        {
            // The slivers left have all vertices on the surface.
            generate_options o;
            o.optimization.enabled = true;
            o.optimization.insertion = false;
            o.optimization.min_dihedral_deg = 10;
            const auto m = generate( test::uv_sphere_mesh( 20, 40 ).view(), o ).value();
            const auto r = report_unmet( m.mesh, o, m.statistics.refinement );
            EXPECT_GT( r.dihedral_violations, 0u );
            EXPECT_EQ( r.radius_edge_violations + r.size_violations, 0u ); // refinement disabled: not checked
            EXPECT_EQ( r.by_cause[ static_cast<std::size_t>( unmet_cause::boundary_only ) ], total( r ) );
        }
    } // namespace
} // namespace tetramesh
