// Joining a point to the boundary of its cavity, and the tetrahedra around an edge.

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/editing/working_mesh.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/stopwatch.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <set>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        using geometry::point3d;

        std::vector<point3d> random_points( std::size_t n, unsigned seed )
        {
            std::mt19937_64 rng( seed );
            const auto coordinate = [ & ]
            {
                return static_cast<double>( rng() >> 11 ) * 0x1p-53;
            };
            std::vector<point3d> p( n );
            for ( auto& q : p ) q = { coordinate(), coordinate(), coordinate() };
            return p;
        }

        class Star : public testing::Test
        {
        protected:
            Star() : m_tr( triangulation::build( random_points( 300, 7 ) ).value() )
            {
                m_point = point_editor( m_tr ).add_interior( { 0.48, 0.52, 0.51 } );
                const auto no_constraint = []( const std::array<index_t, 3>& )
                {
                    return false;
                };
                index_t start = 0;
                while ( !m_tr.alive( start ) || m_tr.is_ghost( start ) ) ++start;
                m_cavity = m_tr.find_cavity( m_point, start, no_constraint ).value();
            }

            void expect_refused( const triangulation::cavity& c )
            {
                const auto before = m_tr.finite_tetrahedra();
                const auto created = m_tr.commit_cavity( m_point, c );
                ASSERT_FALSE( created );
                EXPECT_EQ( created.error().code, error_code::invalid_input );
                EXPECT_EQ( m_tr.finite_tetrahedra(), before );
            }

            triangulation m_tr;
            index_t m_point = invalid_index;
            triangulation::cavity m_cavity;
        };

        TEST_F( Star, JoinsThePointToEveryBoundaryFace )
        {
            const auto created = m_tr.commit_cavity( m_point, m_cavity );
            ASSERT_TRUE( created );
            ASSERT_EQ( created->size(), m_cavity.boundary.size() );
            for ( std::size_t k = 0; k < created->size(); ++k )
            {
                const auto& v = m_tr.tet( ( *created )[ k ] ).v;
                EXPECT_TRUE( editing::has_vertex( v, m_point ) );
                for ( const index_t x : m_cavity.boundary[ k ].face ) EXPECT_TRUE( editing::has_vertex( v, x ) );
            }
            const auto check = check_triangulation( m_tr, check_level::global );
            EXPECT_TRUE( check.ok ) << check.message;
        }

        TEST_F( Star, RefusesABoundaryThatIsNotClosed )
        {
            auto open = m_cavity;
            open.boundary.pop_back();
            expect_refused( open );
            auto twice = m_cavity;
            twice.boundary.push_back( twice.boundary.front() );
            expect_refused( twice );
            auto empty = m_cavity;
            empty.tets.clear();
            empty.boundary.clear();
            expect_refused( empty );
        }

        TEST_F( Star, RefusesToLoseAVertex )
        {
            auto larger = m_cavity;
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
                if ( m_tr.alive( t ) && !m_tr.is_ghost( t ) &&
                     std::find( larger.tets.begin(), larger.tets.end(), t ) == larger.tets.end() )
                    larger.tets.push_back( t );
            expect_refused( larger );
        }

        // Around a point near the center of an ellipsoid of points, with scattered constraint edges.
        // The cavity is reduced in more than 100 steps.
        TEST( Cavity, LargeOneIsReducedStepByStep )
        {
            std::vector<point3d> points = random_points( 20000, 3 );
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
            const auto no_constraint = []( const std::array<index_t, 3>& )
            {
                return false;
            };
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

        TEST_F( Star, FindsTheTetrahedraAroundEveryEdge )
        {
            std::set<std::array<index_t, 2>> edges;
            for ( const auto& v : m_tr.finite_tetrahedra() )
                editing::for_each_edge( v,
                                        [ & ]( index_t a, index_t b )
                                        {
                                            edges.insert( { a, b } );
                                        } );
            editing::face_map faces;
            editing::edge_map segments;
            std::vector<char> meshed;
            std::vector<std::int32_t> region;
            const editing::working_mesh mesh{ m_tr, faces, segments, meshed, region };
            std::vector<index_t> ring;
            for ( const auto& [ a, b ] : edges )
            {
                std::vector<index_t> expected;
                for ( index_t t = 0; t < m_tr.slot_count(); ++t )
                    if ( m_tr.alive( t ) && editing::has_vertex( m_tr.tet( t ).v, a ) &&
                         editing::has_vertex( m_tr.tet( t ).v, b ) )
                        expected.push_back( t );
                mesh.edge_star( a, b, ring );
                std::sort( ring.begin(), ring.end() );
                EXPECT_EQ( ring, expected );
                std::erase_if( expected,
                               [ & ]( index_t t )
                               {
                                   return m_tr.is_ghost( t );
                               } );
                mesh.finite_edge_star( a, b, ring );
                std::sort( ring.begin(), ring.end() );
                EXPECT_EQ( ring, expected );
            }
            std::size_t missing = 0;
            for ( index_t a = 0; a < 20; ++a )
                for ( index_t b = a + 1; b < 300; ++b )
                    if ( !edges.count( { a, b } ) && !edges.count( { b, a } ) )
                    {
                        ++missing;
                        EXPECT_FALSE( m_tr.has_edge( a, b ) );
                        mesh.edge_star( a, b, ring );
                        EXPECT_TRUE( ring.empty() );
                    }
            EXPECT_GT( missing, 0u );
        }
    } // namespace
} // namespace tetramesh::delaunay
