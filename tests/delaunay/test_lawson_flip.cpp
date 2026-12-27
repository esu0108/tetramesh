#include "triangulations.hpp"

#include "tetramesh/delaunay/lawson_flip.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        const auto never = []( const auto&... )
        {
            return false;
        };
        const auto always = []( const auto&... )
        {
            return true;
        };

        // Calls f for each inner face, until it returns true. False if it never does.
        template <typename F>
        bool any_inner_face( const triangulation& tr, F&& f )
        {
            for ( index_t t = 0; t < tr.slot_count(); ++t )
                for ( std::size_t i = 0; i < 4 && tr.alive( t ) && !tr.is_ghost( t ); ++i )
                    if ( const auto face = inner_face_at( tr, t, i ); face && f( *face ) ) return true;
            return false;
        }

        TEST( LawsonFlip, RestoresTheDelaunayProperty )
        {
            auto built = triangulation::build( test::random_points( 200, 5 ) );
            ASSERT_TRUE( built );
            triangulation& tr = built.value();
            const auto flip_where = [ & ]( const auto& wanted )
            {
                return any_inner_face( tr,
                                       [ & ]( const inner_face& f )
                                       {
                                           if ( !wanted( f ) ) return false;
                                           const auto flip = find_flip( tr, f, { never, never, never } );
                                           return flip && tr.replace_tetrahedra( flip->old(), flip->now() ).has_value();
                                       } );
            };
            const auto violates = [ & ]( const inner_face& f )
            {
                return violates_delaunay( tr, f );
            };
            std::mt19937 random( 1 );
            for ( int k = 0; k < 100; ++k )
                flip_where(
                    [ & ]( const inner_face& )
                    {
                        return random() % 100 == 0;
                    } );
            EXPECT_TRUE( any_inner_face( tr, violates ) );
            int flips = 0;
            while ( flips < 10000 && flip_where( violates ) ) ++flips;
            EXPECT_GT( flips, 0 );
            EXPECT_FALSE( any_inner_face( tr, violates ) );
        }

        // A square of vertices 0 to 3 with the diagonal 01, and apexes above and, except on the
        // hull, below.
        struct square
        {
            explicit square( bool on_hull ) : tr( make( on_hull ) ) {}
            static triangulation make( bool on_hull )
            {
                std::vector<std::array<double, 3>> points{
                    { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
                std::vector<std::array<index_t, 4>> tetrahedra{ { 1, 0, 2, 4 }, { 0, 1, 3, 4 } };
                if ( !on_hull )
                {
                    points.push_back( { 0, 0, -1 } );
                    tetrahedra.insert( tetrahedra.end(), { { 0, 1, 2, 5 }, { 1, 0, 3, 5 } } );
                }
                for ( auto& v : tetrahedra )
                    if ( geometry::orient3d( points[ v[ 0 ] ], points[ v[ 1 ] ], points[ v[ 2 ] ], points[ v[ 3 ] ] ) ==
                         geometry::sign::negative )
                        std::swap( v[ 0 ], v[ 1 ] );
                return std::move(
                    triangulation::from_tetrahedra( geometry::point_store( points ), tetrahedra ).value() );
            }
            // Between the tetrahedra above.
            [[nodiscard]] inner_face face() const
            {
                inner_face found{};
                EXPECT_TRUE( any_inner_face( tr,
                                             [ & ]( const inner_face& f )
                                             {
                                                 found = f;
                                                 return support::sorted( f.vertices ) == support::triple{ 0, 1, 4 };
                                             } ) );
                return found;
            }
            triangulation tr;
        };

        TEST( LawsonFlip, ReplacesTheDiagonalOfASquare )
        {
            for ( const bool on_hull : { false, true } )
            {
                square s( on_hull );
                const auto flip = find_flip( s.tr, s.face(), { never, never, never } );
                ASSERT_TRUE( flip );
                ASSERT_TRUE( flip->removed_edge() );
                EXPECT_EQ( flip->old().size(), 4u );
                EXPECT_EQ( flip->now().size(), 4u );
                ASSERT_TRUE( s.tr.replace_tetrahedra( flip->old(), flip->now() ) );
                EXPECT_FALSE( s.tr.has_edge( 0, 1 ) );
                EXPECT_TRUE( s.tr.has_edge( 2, 3 ) );
            }
        }

        TEST( LawsonFlip, KeepsConstraints )
        {
            const square s( false );
            const inner_face f = s.face();
            EXPECT_FALSE( find_flip( s.tr, f, { always, never, never } ) );
            EXPECT_FALSE( find_flip( s.tr, f, { never, always, never } ) );
            const auto is_in_square = []( const support::triple& g )
            {
                return g[ 0 ] < 4 && g[ 1 ] < 4 && g[ 2 ] < 4;
            };
            EXPECT_FALSE( find_flip( s.tr, f, { never, is_in_square, never } ) );
            EXPECT_TRUE( find_flip( s.tr, f, { never, is_in_square, always } ) );
        }
    } // namespace
} // namespace tetramesh::delaunay
