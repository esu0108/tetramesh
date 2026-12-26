// The search for the tetrahedra that a new point replaces.

#include "triangulations.hpp"

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/stopwatch.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <set>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        using geometry::point3d;
        using test::no_constraint;

        TEST( Cavity, LargeOneIsReducedStepByStep )
        {
            std::vector<point3d> points = test::random_points( 20000, 3 );
            for ( point3d& p : points )
            {
                p = geometry::unit_vector( geometry::sub( p, { 0.5, 0.5, 0.5 } ) ).value();
                p[ 2 ] *= 0.9;
            }
            const support::stopwatch build_time;
            auto tr = triangulation::build( points ).value();
            const double built = build_time.total();
            const index_t p = point_editor( tr ).add_interior( { 0.01, 0.02, 0.03 } );
            index_t start = 0;
            while ( !tr.alive( start ) || tr.is_ghost( start ) ) ++start;
            const auto is_constraint_edge = []( index_t a, index_t b )
            {
                return ( std::uint64_t{ std::min( a, b ) } * 2654435761u + std::max( a, b ) * 40503u ) % 1000 == 0;
            };
            const support::stopwatch search_time;
            const auto c = tr.find_cavity( p, start, no_constraint, {}, is_constraint_edge );
            EXPECT_LT( search_time.total(), 5 * built );
            ASSERT_TRUE( c );
            EXPECT_GT( c->tets.size(), 1000u );

            std::set<std::array<index_t, 2>> boundary;
            for ( const triangulation::cavity_face& on : c->boundary )
            {
                const auto& f = on.face;
                EXPECT_EQ( geometry::orient3d( tr.store(), f[ 0 ], f[ 1 ], f[ 2 ], p ), geometry::sign::positive );
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const index_t a = f[ e ], b = f[ ( e + 1 ) % 3 ];
                    boundary.insert( { std::min( a, b ), std::max( a, b ) } );
                }
            }
            for ( const index_t t : c->tets )
                editing::for_each_edge( tr.tet( t ).v,
                                        [ & ]( index_t a, index_t b )
                                        {
                                            if ( !is_constraint_edge( a, b ) ) return;
                                            EXPECT_TRUE( boundary.contains( { std::min( a, b ), std::max( a, b ) } ) );
                                        } );
        }

        // Under a square face, one corner of which lies above the plane of the others by 5 times
        // the tolerance.
        TEST( Cavity, NoThinTetrahedronStaysBetweenThePointAndTheSurface )
        {
            constexpr double tolerance = 1e-7;
            const std::vector<point3d> points{
                { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 5 * tolerance }, { 0.5, 0.5, -1 } };
            const std::vector<std::vector<index_t>> no_planes;
            const geometry::point_store store(
                points, std::make_shared<const geometry::common_planes>( points.size(), no_planes, tolerance ) );
            std::vector<std::array<index_t, 4>> tets{ { 0, 1, 2, 4 }, { 0, 2, 3, 4 }, { 0, 1, 2, 3 } };
            for ( auto& v : tets )
                if ( geometry::orient3d( store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == geometry::sign::negative )
                    std::swap( v[ 0 ], v[ 1 ] );
            auto tr = triangulation::from_tetrahedra( store, tets ).value();
            const index_t p = point_editor( tr ).add_interior( { 0.5, 0.4, -0.3 } );
            const auto& thin = tets[ 2 ];
            ASSERT_EQ( geometry::insphere( tr.store(), thin[ 0 ], thin[ 1 ], thin[ 2 ], thin[ 3 ], p ),
                       geometry::sign::zero );

            std::vector<index_t> around;
            tr.star( 4, around );
            const auto c = tr.find_cavity( p, around.front(), no_constraint );
            ASSERT_TRUE( c );
            EXPECT_EQ( c->tets.size(), tets.size() );
        }

        TEST( Cavity, FindsTheEdgeBeforeAFaceWhoseCircumcircleContainsThePoint )
        {
            const auto is_constraint = []( const std::array<index_t, 3>& f )
            {
                return std::find( f.begin(), f.end(), index_t{ 4 } ) == f.end();
            };
            const auto contains_the_point = []( const std::array<index_t, 3>& f )
            {
                return support::sorted( f ) == std::array<index_t, 3>{ 0, 1, 3 };
            };
            const auto is_constraint_edge = []( index_t a, index_t b )
            {
                return a != 4 && b != 4;
            };
            for ( const bool obtuse : { true, false } )
            {
                const test::faces_in_a_plane shape( obtuse );
                auto tr =
                    triangulation::from_tetrahedra( geometry::point_store( shape.points ), shape.tetrahedra ).value();
                const index_t p = point_editor( tr ).add_interior( shape.point );
                std::vector<index_t> around;
                tr.star( 3, around );
                const auto c =
                    tr.find_cavity( p, around.front(), is_constraint, contains_the_point, is_constraint_edge );
                ASSERT_TRUE( c );
                EXPECT_EQ( c->tets.size(), 2u ); // with the ghost beyond the face
                ASSERT_EQ( c->edges_between.size(), obtuse ? 1u : 0u );
                for ( const auto& [ a, b ] : c->edges_between ) EXPECT_EQ( std::minmax( a, b ), std::minmax( 0u, 1u ) );
            }
        }
    } // namespace
} // namespace tetramesh::delaunay
