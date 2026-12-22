#include "predicate_test_util.hpp"

#include <random>
#include <vector>

namespace tetramesh::geometry
{
    namespace
    {
        using namespace testutil;

        constexpr double ulp_half = 0x1p-53; // ulp in [ 0.5, 1 )

        // Points a few ulps around the line bc, after Shewchuk.
        TEST( Orient2dDegenerate, UlpGridAroundLine )
        {
            const point2d b{ 12, 12 }, c{ 24, 24 };
            int naive_wrong = 0;
            for ( int i = 0; i < 256; ++i )
            {
                for ( int j = 0; j < 256; ++j )
                {
                    const point2d a{ 0.5 + i * ulp_half, 0.5 + j * ulp_half };
                    const int ref = check_orient2d( a, b, c );
                    const double naive = ( a.x - c.x ) * ( b.y - c.y ) - ( a.y - c.y ) * ( b.x - c.x );
                    const int naive_sign = naive > 0 ? 1 : ( naive < 0 ? -1 : 0 );
                    if ( naive_sign != ref ) ++naive_wrong;
                }
            }
            // Naive evaluation fails here.
            EXPECT_GT( naive_wrong, 0 );
            RecordProperty( "naive_wrong_of_65536", naive_wrong );
        }

        TEST( Orient3dDegenerate, UlpGridAroundPlane )
        {
            // p is on the line ab.
            const point3d a{ 12, 12, 12 }, b{ 24, 24, 24 }, c{ 1, 2, 3 };
            int zeros = 0;
            for ( int i = -64; i < 64; ++i )
            {
                for ( int j = -64; j < 64; ++j )
                {
                    const point3d d{ 0.5 + i * ulp_half, 0.5 + j * ulp_half, 0.5 };
                    if ( check_orient3d( a, b, c, d ) == 0 ) ++zeros;
                }
            }
            EXPECT_GT( zeros, 0 );
        }

        TEST( Orient3dDegenerate, ExactlyCoplanarIntegerPointsWithLargeOffset )
        {
            // On x + 2y - 3z = 7, translated.
            std::mt19937_64 rng( 11 );
            std::uniform_int_distribution<int> dist( -1000, 1000 );
            const double off = 0x1p40;
            auto plane_point = [ & ]
            {
                const int y = dist( rng ), z = dist( rng );
                const int x = 7 - 2 * y + 3 * z;
                return point3d{ x + off, y - off, z + 0.5 * off };
            };
            for ( int k = 0; k < 2000; ++k )
            {
                EXPECT_EQ( check_orient3d( plane_point(), plane_point(), plane_point(), plane_point() ), 0 );
            }
        }

        TEST( Orient2dDegenerate, ExactlyCollinear )
        {
            std::mt19937_64 rng( 12 );
            std::uniform_int_distribution<int> dist( -100000, 100000 );
            for ( int k = 0; k < 2000; ++k )
            {
                const double t0 = dist( rng ), t1 = dist( rng ), t2 = dist( rng );
                auto p = []( double t )
                {
                    return point2d{ 3.0 * t + 1e9, -7.0 * t - 1e9 };
                };
                EXPECT_EQ( check_orient2d( p( t0 ), p( t1 ), p( t2 ) ), 0 );
            }
        }

        std::vector<point2d> circle5()
        {
            std::vector<point2d> pts;
            for ( int x = -5; x <= 5; ++x )
                for ( int y = -5; y <= 5; ++y )
                    if ( x * x + y * y == 25 ) pts.push_back( { double( x ), double( y ) } );
            return pts;
        }

        std::vector<point3d> sphere5()
        {
            std::vector<point3d> pts;
            for ( int x = -5; x <= 5; ++x )
                for ( int y = -5; y <= 5; ++y )
                    for ( int z = -5; z <= 5; ++z )
                        if ( x * x + y * y + z * z == 25 ) pts.push_back( { double( x ), double( y ), double( z ) } );
            return pts;
        }

        TEST( IncircleDegenerate, CocircularIsZeroUnderTranslationAndScaling )
        {
            const auto base = circle5();
            ASSERT_EQ( base.size(), 12u );
            const double scales[] = { 1.0, 0x1p100, 0x1p-100 };
            for ( double s : scales )
            {
                std::vector<point2d> p;
                for ( const auto& q : base ) p.push_back( { ( q.x + 1e6 ) * s, ( q.y - 3e6 ) * s } );
                for ( std::size_t i = 0; i < p.size(); ++i )
                    for ( std::size_t j = i + 1; j < p.size(); ++j )
                        for ( std::size_t k = j + 1; k < p.size(); ++k )
                            for ( std::size_t l = 0; l < p.size(); ++l )
                                EXPECT_EQ( check_incircle( p[ i ], p[ j ], p[ k ], p[ l ] ), 0 );
            }
        }

        TEST( InsphereDegenerate, CosphericalIsZeroUnderTranslationAndScaling )
        {
            const auto base = sphere5();
            ASSERT_EQ( base.size(), 30u );
            const double scales[] = { 1.0, 0x1p100, 0x1p-100 };
            std::mt19937_64 rng( 13 );
            std::uniform_int_distribution<std::size_t> pick( 0, base.size() - 1 );
            for ( double s : scales )
            {
                auto tr = [ s ]( const point3d& q )
                {
                    return point3d{ ( q[ 0 ] + 1e6 ) * s, ( q[ 1 ] - 3e6 ) * s, ( q[ 2 ] + 7e5 ) * s };
                };
                for ( int k = 0; k < 3000; ++k )
                {
                    EXPECT_EQ( check_insphere( tr( base[ pick( rng ) ] ), tr( base[ pick( rng ) ] ),
                                               tr( base[ pick( rng ) ] ), tr( base[ pick( rng ) ] ),
                                               tr( base[ pick( rng ) ] ) ),
                               0 );
                }
            }
        }

        TEST( InsphereDegenerate, UlpPerturbationOffSphere )
        {
            const point3d a{ 1, 0, 0 }, b{ 0, 1, 0 }, c{ 0, 0, 1 }, d{ -1, 0, 0 };
            ASSERT_NE( check_orient3d( a, b, c, d ), 0 );
            const int orient = check_orient3d( a, b, c, d );
            for ( int k = -64; k <= 64; ++k )
            {
                // Through the sphere at (0, 0, -1), in exact steps.
                const point3d e{ 0, 0, -1.0 + k * 0x1p-52 };
                const int s = check_insphere( a, b, c, d, e );
                const int expected_inside = k > 0 ? 1 : ( k < 0 ? -1 : 0 );
                EXPECT_EQ( s, expected_inside * orient ) << "k=" << k;
            }
        }

        TEST( PredicatesDegenerate, DuplicatePoints )
        {
            const point3d a{ 0.1, 0.2, 0.3 }, b{ 1.1, -0.7, 0.2 }, c{ 0.4, 0.9, -1.3 }, d{ -0.2, 0.3, 0.8 };
            EXPECT_EQ( check_orient3d( a, a, b, c ), 0 );
            EXPECT_EQ( check_orient3d( a, b, c, c ), 0 );
            EXPECT_EQ( check_insphere( a, b, c, d, a ), 0 );
            EXPECT_EQ( check_insphere( a, a, b, c, d ), 0 );
            const point2d p{ 0.1, 0.2 }, q{ 0.7, -0.4 }, r{ -0.3, 0.9 };
            EXPECT_EQ( check_orient2d( p, p, q ), 0 );
            EXPECT_EQ( check_incircle( p, q, r, q ), 0 );
        }

        TEST( PredicatesDegenerate, NearlyIdenticalCoordinates )
        {
            // A few ulps around 1.
            std::mt19937_64 rng( 14 );
            std::uniform_int_distribution<int> k( 0, 7 );
            auto v = [ & ]
            {
                return 1.0 + k( rng ) * 0x1p-52;
            };
            for ( int it = 0; it < 3000; ++it )
            {
                check_orient3d( { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() } );
                check_insphere( { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() },
                                { v(), v(), v() } );
                check_orient2d( { v(), v() }, { v(), v() }, { v(), v() } );
                check_incircle( { v(), v() }, { v(), v() }, { v(), v() }, { v(), v() } );
            }
        }

        TEST( PredicatesDegenerate, ExtremeScalesNearRangeLimits )
        {
            std::mt19937_64 rng( 15 );
            std::uniform_real_distribution<double> u( 1.0, 2.0 );
            std::bernoulli_distribution n( 0.5 );
            for ( double s : { 0x1p+130, 0x1p-95 } )
            {
                auto v = [ & ]
                {
                    return ( n( rng ) ? -1.0 : 1.0 ) * u( rng ) * s;
                };
                for ( int it = 0; it < 500; ++it )
                {
                    check_orient3d( { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() } );
                    check_insphere( { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() }, { v(), v(), v() },
                                    { v(), v(), v() } );
                }
            }
        }

        TEST( PredicatesDegenerate, MixedCoordinateScales )
        {
            std::mt19937_64 rng( 16 );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            auto p = [ & ]
            {
                return point3d{ u( rng ) * 1e6, u( rng ) * 1e-6, u( rng ) };
            };
            for ( int it = 0; it < 2000; ++it )
            {
                check_orient3d( p(), p(), p(), p() );
                check_insphere( p(), p(), p(), p(), p() );
            }
        }
    } // namespace
} // namespace tetramesh::geometry
