#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/editing/triangle_chart.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace tetramesh::editing
{
    namespace
    {
        class ConstraintTable : public ::testing::Test
        {
        protected:
            void SetUp() override
            {
                const std::vector<geometry::point3d> points{
                    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 1, 1 } };
                auto built = delaunay::triangulation::build( points );
                ASSERT_TRUE( built.has_value() );
                face_map faces;
                faces[ { 0, 1, 2 } ] = 5;
                edge_map edges;
                edges[ support::edge_key( 0, 1 ) ] = input_segment{ 0, 1 };
                m_mesh.emplace( std::move( *built ), std::move( faces ), std::move( edges ),
                                std::vector<std::int32_t>() );
            }
            std::optional<constrained_mesh> m_mesh;
        };

        TEST_F( ConstraintTable, WithoutChangesWritesTheMaps )
        {
            constrained_mesh& m = *m_mesh;
            constraint_table table( m );
            ASSERT_NE( table.find_face( { 0, 1, 2 } ), nullptr );
            EXPECT_EQ( *table.find_face( { 0, 1, 2 } ), 5u );
            EXPECT_TRUE( table.is_constraint( { 2, 0, 1 } ) );
            EXPECT_FALSE( table.has_face( { 0, 1, 3 } ) );
            table.set_face( { 0, 1, 3 }, 6 );
            table.erase_face( { 0, 1, 2 } );
            table.erase_edge( support::edge_key( 0, 1 ) );
            EXPECT_EQ( m.faces().size(), 1u );
            EXPECT_TRUE( table.has_face( { 0, 1, 3 } ) );
            EXPECT_TRUE( m.edges().empty() );
        }

        TEST_F( ConstraintTable, ChangesOfARegionStayApartUntilTheyAreApplied )
        {
            constrained_mesh& m = *m_mesh;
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

        // One tetrahedron above the triangle 012, in region 7, and one below, in region 8. Its
        // tetrahedra keep to one side of the triangle.
        class ConstrainedMesh : public ::testing::Test
        {
        protected:
            void expect_regions( std::size_t tetrahedra ) const
            {
                std::size_t found = 0;
                for ( index_t t = 0; t < m_mesh.tr().slot_count(); ++t )
                {
                    if ( !m_mesh.is_tetrahedron( t ) ) continue;
                    ++found;
                    double height = 0;
                    for ( const vec& p : m_mesh.corners( m_mesh.tr().tet( t ).v ) ) height += p[ 2 ];
                    EXPECT_EQ( m_mesh.region_of( t ), height > 0 ? 7 : 8 );
                }
                EXPECT_EQ( found, tetrahedra );
            }

            constrained_mesh m_mesh{ delaunay::triangulation::from_tetrahedra(
                                         geometry::point_store( std::vector<geometry::point3d>{
                                             { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 4 }, { 0, 0, -4 } } ),
                                         std::vector<tetrahedron_vertices>{ { 0, 1, 2, 3 }, { 1, 0, 2, 4 } } )
                                         .value(),
                                     {},
                                     {},
                                     { 7, 8 } };
            std::vector<index_t> m_created;
        };

        TEST_F( ConstrainedMesh, NewTetrahedraInheritTheRegion )
        {
            const auto triangle = []( const std::array<index_t, 3>& f )
            {
                return support::sorted( f ) == support::triple{ 0, 1, 2 };
            };
            const index_t above = m_mesh.points().add_interior( { 1, 1, 1 } );
            const auto cavity = delaunay::find_cavity( m_mesh.tr(), above, 0, triangle );
            ASSERT_TRUE( cavity );
            const auto star = m_mesh.insert( above, *cavity );
            ASSERT_TRUE( star );
            expect_regions( 5 );

            const index_t below = m_mesh.points().add_interior( { 1, 1, -1 } );
            const std::vector<tetrahedron_vertices> four{
                { below, 0, 2, 4 }, { 1, below, 2, 4 }, { 1, 0, below, 4 }, { 1, 0, 2, below } };
            ASSERT_TRUE( m_mesh.insert( below, std::array<index_t, 1>{ 1 }, four, std::array<index_t, 4>{ 1, 1, 1, 1 },
                                        m_created ) );
            expect_regions( 8 );

            // Slots freed on one side can be used on the other.
            const std::vector<index_t> old = m_created;
            const std::vector<tetrahedron_vertices> one{ { 1, 0, 2, 4 } };
            ASSERT_TRUE( m_mesh.replace( old, one, std::array{ old[ 0 ] }, m_created, nullptr, below ) );
            const std::vector<tetrahedron_vertices> other{ { 0, 1, 2, 3 } };
            ASSERT_TRUE( m_mesh.replace( *star, other, std::array{ star->front() }, m_created, nullptr, above ) );
            expect_regions( 2 );
        }

        TEST_F( ConstrainedMesh, ARefusedChangeLeavesTheRegions )
        {
            const std::vector<tetrahedron_vertices> inverted{ { 1, 0, 2, 3 } };
            EXPECT_FALSE(
                m_mesh.replace( std::array<index_t, 1>{ 0 }, inverted, std::array<index_t, 1>{ 1 }, m_created ) );
            expect_regions( 2 );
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
} // namespace tetramesh::editing
