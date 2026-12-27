#include "tetramesh/support/polygon_triangulation.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <random>
#include <vector>

namespace tetramesh::support
{
    namespace
    {
        // Of all triangulations of the vertices i, ..., j.
        template <typename Cost>
        int least_cost( std::size_t i, std::size_t j, const Cost& cost )
        {
            if ( j == i + 1 ) return 0;
            int best = std::numeric_limits<int>::max();
            for ( std::size_t k = i + 1; k < j; ++k )
                best = std::min( best, least_cost( i, k, cost ) + least_cost( k, j, cost ) + cost( i, k, j ) );
            return best;
        }

        TEST( PolygonTriangulation, FindsTheBest )
        {
            std::mt19937 random( 1 );
            for ( std::size_t n = 3; n <= 9; ++n )
            {
                std::vector<int> costs( n * n * n );
                for ( int& c : costs ) c = static_cast<int>( random() % 100 );
                const auto cost = [ & ]( std::size_t i, std::size_t k, std::size_t j )
                {
                    return costs[ ( i * n + k ) * n + j ];
                };
                const int expected = least_cost( 0, n - 1, cost );
                using triangulation = polygon_triangulation<int>;
                const auto run = [ & ]( triangulation& t, int bound )
                {
                    t.run( 0, bound, std::less{},
                           [ & ]( std::size_t i, std::size_t k, std::size_t j, int left, int right, int )
                           {
                               return left + right + cost( i, k, j );
                           } );
                };
                std::vector<triangulation::part> storage( n * n );
                triangulation t( storage, n );
                run( t, expected + 1 );
                EXPECT_EQ( t.value(), expected );
                int sum = 0;
                std::size_t triangles = 0;
                t.for_each_triangle(
                    [ & ]( std::size_t i, std::size_t k, std::size_t j )
                    {
                        sum += cost( i, k, j );
                        ++triangles;
                    } );
                EXPECT_EQ( sum, expected );
                EXPECT_EQ( triangles, n - 2 );
                run( t, expected );
                EXPECT_EQ( t.value(), expected ) << "the bound: nothing better";
            }
        }
    } // namespace
} // namespace tetramesh::support
