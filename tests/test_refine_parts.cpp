#include "tetramesh/refine/attempt_memory.hpp"
#include "tetramesh/refine/constraint_table.hpp"
#include "tetramesh/refine/triangle_chart.hpp"

#include <gtest/gtest.h>

#include <optional>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        TEST( AttemptMemory, AnEdgeIsTriedAgainOnceAnEndWasTouched )
        {
            attempt_memory memory;
            const std::uint64_t edge = support::directed_edge_key( 3, 7 );
            EXPECT_FALSE( memory.edge_would_fail( edge ) );
            memory.touch( 3 );
            memory.edge_failed( edge );
            EXPECT_TRUE( memory.edge_would_fail( edge ) );
            EXPECT_FALSE( memory.edge_would_fail( support::directed_edge_key( 7, 3 ) ) );
            memory.touch( 5 );
            EXPECT_TRUE( memory.edge_would_fail( edge ) );
            memory.touch( 7 );
            EXPECT_FALSE( memory.edge_would_fail( edge ) );
        }

        TEST( AttemptMemory, AVertexIsTriedAgainOnceItWasTouched )
        {
            attempt_memory memory;
            EXPECT_FALSE( memory.vertex_would_fail( 4 ) );
            memory.vertex_failed( 4 ); // before any change
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
            memory.touch( 2 );
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
            memory.touch( 4 );
            EXPECT_FALSE( memory.vertex_would_fail( 4 ) );
            memory.vertex_failed( 4 );
            EXPECT_TRUE( memory.vertex_would_fail( 4 ) );
        }

        TEST( AttemptMemory, ARegionSeesTheSharedRecordsAndMergesItsOwn )
        {
            attempt_memory memory;
            memory.reserve( 10 );
            const std::uint64_t before = support::directed_edge_key( 1, 2 ),
                                inside = support::directed_edge_key( 3, 4 );
            memory.edge_failed( before );
            attempt_memory region( memory );
            EXPECT_TRUE( region.edge_would_fail( before ) );
            region.touch( 3 );
            region.edge_failed( inside );
            EXPECT_TRUE( region.edge_would_fail( inside ) );
            EXPECT_FALSE( memory.edge_would_fail( inside ) );
            memory.merge( region );
            EXPECT_TRUE( memory.edge_would_fail( inside ) );
            memory.touch( 4 );
            EXPECT_FALSE( memory.edge_would_fail( inside ) );
        }

        TEST( AttemptMemory, ForgettingStaleRecordsChangesNoAnswer )
        {
            constexpr index_t n = 6000;
            attempt_memory memory;
            for ( index_t v = 0; v < n; ++v ) memory.edge_failed( support::directed_edge_key( v, v + 1 ) );
            for ( index_t v = 0; v < n; v += 3 ) memory.touch( v );
            std::vector<bool> expected;
            for ( index_t v = 0; v < n; ++v )
                expected.push_back( memory.edge_would_fail( support::directed_edge_key( v, v + 1 ) ) );
            memory.forget_stale();
            for ( index_t v = 0; v < n; ++v )
                ASSERT_EQ( memory.edge_would_fail( support::directed_edge_key( v, v + 1 ) ), expected[ v ] ) << v;
        }

        class ConstraintTable : public ::testing::Test
        {
        protected:
            void SetUp() override
            {
                const std::vector<geometry::point3d> points{
                    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 1, 1 } };
                auto built = delaunay::triangulation::build( points );
                ASSERT_TRUE( built.has_value() );
                m_tr.emplace( std::move( *built ) );
                m_faces[ { 0, 1, 2 } ] = 5;
                m_edges[ support::edge_key( 0, 1 ) ] = input_segment{ 0, 1 };
            }
            [[nodiscard]] working_mesh mesh() { return { *m_tr, m_faces, m_edges, m_meshed, m_region }; }

            std::optional<delaunay::triangulation> m_tr;
            face_map m_faces;
            edge_map m_edges;
            std::vector<char> m_meshed;
            std::vector<std::int32_t> m_region;
        };

        TEST_F( ConstraintTable, WithoutChangesWritesTheMaps )
        {
            working_mesh m = mesh();
            constraint_table table( m );
            ASSERT_NE( table.find_face( { 0, 1, 2 } ), nullptr );
            EXPECT_EQ( *table.find_face( { 0, 1, 2 } ), 5u );
            EXPECT_TRUE( table.is_constraint( { 2, 0, 1 } ) );
            EXPECT_FALSE( table.has_face( { 0, 1, 3 } ) );
            table.set_face( { 0, 1, 3 }, 6 );
            table.erase_face( { 0, 1, 2 } );
            table.erase_edge( support::edge_key( 0, 1 ) );
            EXPECT_EQ( m_faces.size(), 1u );
            EXPECT_NE( m_faces.find( support::triple{ 0, 1, 3 } ), m_faces.end() );
            EXPECT_TRUE( m_edges.empty() );
        }

        TEST_F( ConstraintTable, ChangesOfARegionStayApartUntilTheyAreApplied )
        {
            working_mesh m = mesh();
            constraint_changes changes;
            constraint_table region( m, &changes );
            const constraint_table shared( m );
            region.erase_face( { 0, 1, 2 } );
            region.set_face( { 0, 1, 3 }, 6 );
            region.erase_edge( support::edge_key( 0, 1 ) );
            region.set_edge( support::edge_key( 1, 2 ), input_segment{ 1, 2 } );
            EXPECT_FALSE( region.has_face( { 0, 1, 2 } ) );
            EXPECT_TRUE( region.has_face( { 0, 1, 3 } ) );
            EXPECT_FALSE( region.has_edge( support::edge_key( 0, 1 ) ) );
            EXPECT_TRUE( region.has_edge( support::edge_key( 1, 2 ) ) );
            EXPECT_TRUE( shared.has_face( { 0, 1, 2 } ) );
            EXPECT_FALSE( shared.has_face( { 0, 1, 3 } ) );
            EXPECT_TRUE( shared.has_edge( support::edge_key( 0, 1 ) ) );
            changes.apply_to( m );
            EXPECT_FALSE( shared.has_face( { 0, 1, 2 } ) );
            ASSERT_NE( shared.find_face( { 0, 1, 3 } ), nullptr );
            EXPECT_EQ( *shared.find_face( { 0, 1, 3 } ), 6u );
            EXPECT_FALSE( shared.has_edge( support::edge_key( 0, 1 ) ) );
            EXPECT_TRUE( shared.has_edge( support::edge_key( 1, 2 ) ) );
        }

        TEST( TriangleChart, ProjectsOntoThePlane )
        {
            const triangle_chart chart( vec{ 1, 1, 1 }, vec{ 3, 1, 1 }, vec{ 2, 4, 1 } );
            const triangle_parameters p = chart.project( vec{ 1 + 2 * 0.25 + 0.5, 1 + 3 * 0.5, 7 } );
            EXPECT_NEAR( p.t, 0.25, 1e-15 );
            EXPECT_NEAR( p.s, 0.5, 1e-15 );
            const vec q = chart.position( p );
            EXPECT_NEAR( q[ 0 ], 2.0, 1e-15 );
            EXPECT_NEAR( q[ 1 ], 2.5, 1e-15 );
            EXPECT_NEAR( q[ 2 ], 1.0, 1e-15 );
        }

        TEST( TriangleChart, PullsOnlyRoundingInside )
        {
            triangle_parameters p{ -1e-12, 0.5 };
            EXPECT_TRUE( pull_inside( p ) );
            EXPECT_EQ( p.t, 0.0 );
            p = { 0.5, 0.5 + 1e-12 };
            EXPECT_TRUE( pull_inside( p ) );
            EXPECT_LE( p.t + p.s, 1.0 );
            p = { -1e-6, 0.5 };
            EXPECT_FALSE( pull_inside( p ) );
            EXPECT_EQ( p.t, -1e-6 );
            const triangle_chart line( vec{ 0, 0, 0 }, vec{ 1, 0, 0 }, vec{ 2, 0, 0 } );
            p = line.project( vec{ 0.5, 0, 0 } );
            EXPECT_FALSE( pull_inside( p ) ); // NaN
        }
    } // namespace
} // namespace tetramesh::refine
