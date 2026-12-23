// Joining a point to the boundary of its cavity, and the tetrahedra around an edge.

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/editing/working_mesh.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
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
