#include "tetramesh/meshed_surface.hpp"
#include "tetramesh/geometry/point.hpp"

#include <tetramesh/generate.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace tetramesh::detail
{
    namespace
    {
        // The unit cube, with two triangles and one surface id per side.
        class MeshedSurface : public ::testing::Test
        {
        protected:
            [[nodiscard]] surface_mesh_view view() const { return { m_coordinates, m_triangles, m_ids, m_segments }; }
            [[nodiscard]] meshed_surface of_input( bool merge ) const
            {
                return { view(), geometry::point_store( geometry::to_points( m_coordinates ) ), merge, 0.0 };
            }
            static std::vector<std::array<index_t, 2>> constraints( const meshed_surface& surface )
            {
                std::vector<std::array<index_t, 2>> out;
                for ( const auto& s : surface.constraint_segments() ) out.push_back( { s.a, s.b } );
                std::sort( out.begin(), out.end() );
                return out;
            }

            std::vector<double> m_coordinates{ 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1 };
            std::vector<index_t> m_triangles{ 0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4,
                                              2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6, 1, 3, 5, 3, 7, 5 };
            std::vector<std::int32_t> m_ids{ 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6 };
            // The diagonal of a side, and one through the inside.
            std::vector<index_t> m_segments{ 2, 1, 7, 0 };
        };

        TEST_F( MeshedSurface, EdgesInsideAFacetAreConstraintsOnlyIfGiven )
        {
            const auto separate = constraints( of_input( false ) );
            const auto merged = constraints( of_input( true ) );
            EXPECT_EQ( separate.size(), 12u + 6u + 1u );
            EXPECT_EQ( merged.size(), 12u + 2u );
            EXPECT_TRUE( std::ranges::binary_search( merged, std::array<index_t, 2>{ 1, 2 } ) );
            EXPECT_TRUE( std::ranges::binary_search( merged, std::array<index_t, 2>{ 0, 7 } ) );
        }

        TEST_F( MeshedSurface, KnowsTheGivenSegments )
        {
            const meshed_surface surface = of_input( true );
            EXPECT_EQ( surface.given_segment( { 1, 2 } ), 0u );
            EXPECT_EQ( surface.given_segment( { 0, 7 } ), 1u );
            EXPECT_FALSE( surface.given_segment( { 0, 1 } ) );
        }

        TEST_F( MeshedSurface, IsTheSameFromTheInputAndFromItsMesh )
        {
            for ( const bool merge : { false, true } )
            {
                generate_options options;
                options.plc = true;
                options.merge_coplanar_facets = merge;
                const auto made = generate( view(), options );
                ASSERT_TRUE( made ) << made.error().message;
                const meshed_surface expected = of_input( merge ), found( view(), made->mesh );
                EXPECT_TRUE( std::ranges::equal( found.triangles(), expected.triangles() ) );
                EXPECT_TRUE( std::ranges::equal( found.triangle_facets(), expected.triangle_facets() ) );
                EXPECT_TRUE( std::ranges::equal( found.surface_ids(), expected.surface_ids() ) );
                EXPECT_EQ( constraints( found ), constraints( expected ) );
            }
        }
    } // namespace
} // namespace tetramesh::detail
