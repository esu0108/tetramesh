// Random input: agrees with the reference, and the filter decides nearly always.

#include "predicate_test_util.hpp"

#include <random>

namespace tetramesh::geometry
{
    namespace
    {
        using namespace testutil;

        TEST( PredicatesRandom, AgreeWithReferenceAndFilterIsEffective )
        {
            std::mt19937_64 rng( 42 );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            auto p2 = [ & ]
            {
                return point2d{ u( rng ), u( rng ) };
            };
            auto p3 = [ & ]
            {
                return point3d{ u( rng ), u( rng ), u( rng ) };
            };

            constexpr int sample_count = 5000;
            int certified[ 4 ] = { 0, 0, 0, 0 };
            for ( int i = 0; i < sample_count; ++i )
            {
                const point2d a = p2(), b = p2(), c = p2(), d = p2();
                check_orient2d( a, b, c );
                check_incircle( a, b, c, d );
                certified[ 0 ] += orient2d_filter( a, b, c ).has_value();
                certified[ 1 ] += incircle_filter( a, b, c, d ).has_value();

                const point3d A = p3(), B = p3(), C = p3(), D = p3(), E = p3();
                check_orient3d( A, B, C, D );
                check_insphere( A, B, C, D, E );
                certified[ 2 ] += orient3d_filter( A, B, C, D ).has_value();
                certified[ 3 ] += insphere_filter( A, B, C, D, E ).has_value();
            }
            for ( int k = 0; k < 4; ++k )
            {
                EXPECT_GE( certified[ k ], sample_count * 99 / 100 ) << "predicate " << k;
            }
        }
    } // namespace
} // namespace tetramesh::geometry
