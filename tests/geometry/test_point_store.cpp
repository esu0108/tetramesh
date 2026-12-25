#include "dyadic_predicates.hpp"
#include "tetramesh/geometry/point_store.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <string>
#include <vector>

namespace tetramesh::geometry
{
    namespace
    {
        using test::dpoint;

        TEST( PointStore, ParameterQuantization )
        {
            EXPECT_EQ( quantize_lnc_parameter( 0.5 ), 0.5 );
            EXPECT_EQ( quantize_lnc_parameter( 0.0 ), lnc_parameter_step );
            EXPECT_EQ( quantize_lnc_parameter( -3.0 ), lnc_parameter_step );
            EXPECT_EQ( quantize_lnc_parameter( 1.0 ), 1.0 - lnc_parameter_step );
            EXPECT_EQ( quantize_lnc_parameter( std::nan( "" ) ), lnc_parameter_step );
            const double q = quantize_lnc_parameter( 0.3 );
            EXPECT_NEAR( q, 0.3, lnc_parameter_step );
            EXPECT_EQ( q / lnc_parameter_step, std::floor( q / lnc_parameter_step ) );
            const double fine = quantize_lnc_parameter( 0.3, fine_lnc_parameter_step );
            EXPECT_NEAR( fine, 0.3, fine_lnc_parameter_step );
            EXPECT_EQ( fine / fine_lnc_parameter_step, std::floor( fine / fine_lnc_parameter_step ) );
        }

        TEST( PointStore, AddImplicitValidation )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 2, 0, 0 }, { 0, 0, 0 } };
            point_store s( p );
            EXPECT_EQ( s.add_implicit( 0, 1, 0.3 ), invalid_index ); // not a multiple of 2^-48
            EXPECT_EQ( s.add_implicit( 0, 2, 0.5 ), invalid_index );
            EXPECT_EQ( s.add_implicit( 0, 7, 0.5 ), invalid_index ); // out of range
            const index_t m = s.add_implicit( 0, 1, 0.5 );
            ASSERT_EQ( m, 3u );
            EXPECT_FALSE( s.is_explicit( m ) );
            EXPECT_EQ( s.add_implicit( 0, m, 0.5 ), invalid_index ); // endpoints must be explicit
            EXPECT_EQ( s.approx( m )[ 0 ], 1.0 );
        }

        TEST( PointStore, ExactCoordinatesMatchDyadicReference )
        {
            std::mt19937_64 rng( 41 );
            std::uniform_real_distribution<double> u( -1e3, 1e3 );
            std::vector<point3d> p( 50 );
            for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
            point_store s( p );
            std::uniform_int_distribution<int> pick( 0, 49 );
            for ( int it = 0; it < 300; ++it )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) );
                if ( a == b ) continue;
                const double t = quantize_lnc_parameter( std::uniform_real_distribution<double>( 0, 1 )( rng ) );
                const index_t v = s.add_implicit( a, b, t );
                ASSERT_NE( v, invalid_index );
                const auto e = s.exact( v );
                const dpoint ref = test::lnc( p[ a ], p[ b ], t );
                for ( int k = 0; k < 3; ++k )
                {
                    test::dyadic sum;
                    for ( double c : e[ static_cast<std::size_t>( k ) ].components() ) sum = sum + test::to_dyadic( c );
                    ASSERT_TRUE( test::exactly_equal( sum, test::coord( ref, k ) ) );
                }
            }
        }

        // Small integers, so that degenerate cases are frequent.
        class MixedPredicates : public ::testing::TestWithParam<bool>
        {
        };

        TEST_P( MixedPredicates, AgreeWithDyadicReference )
        {
            const bool integer_grid = GetParam();
            std::mt19937_64 rng( integer_grid ? 42 : 43 );
            std::uniform_int_distribution<int> gi( 0, 3 );
            std::uniform_real_distribution<double> gr( -1.0, 1.0 );
            std::vector<point3d> p( 24 );
            for ( auto& q : p )
            {
                q = integer_grid ? point3d{ double( gi( rng ) ), double( gi( rng ) ), double( gi( rng ) ) }
                                 : point3d{ gr( rng ), gr( rng ), gr( rng ) };
            }
            point_store s( p );
            std::vector<dpoint> ref;
            for ( const auto& q : p ) ref.push_back( test::to_dpoint( q ) );
            std::uniform_int_distribution<int> pick( 0, 23 );
            const double ts[] = { 0.5, 0.25, 0.75, 0.125, quantize_lnc_parameter( 1.0 / 3.0 ) };
            std::uniform_int_distribution<int> pt( 0, 4 );
            for ( int i = 0; i < 40; ++i )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) );
                const double t = ts[ pt( rng ) ];
                const index_t v = s.add_implicit( a, b, t );
                if ( v == invalid_index ) continue;
                ref.push_back( test::lnc( p[ a ], p[ b ], t ) );
            }
            std::uniform_int_distribution<std::size_t> any( 0, ref.size() - 1 );
            int zeros = 0;
            for ( int it = 0; it < 1500; ++it )
            {
                index_t id[ 5 ];
                for ( auto& x : id ) x = static_cast<index_t>( any( rng ) );
                const auto& R = ref;
                const int o = to_int( orient3d( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) );
                ASSERT_EQ( o, test::dref_orient3d( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) )
                    << "orient3d it=" << it;
                zeros += o == 0;
                ASSERT_EQ( to_int( insphere( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] ) ),
                           test::dref_insphere( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ], R[ id[ 4 ] ] ) )
                    << "insphere it=" << it;
                for ( int axis = 0; axis < 3; ++axis )
                {
                    ASSERT_EQ( to_int( orient2d_dropped( s, id[ 0 ], id[ 1 ], id[ 2 ], axis ) ),
                               test::dref_orient2d_dropped( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], axis ) );
                }
                const bool same = test::exactly_equal( test::dsub( R[ id[ 0 ] ].x, R[ id[ 1 ] ].x ), test::dyadic{} ) &&
                                  test::exactly_equal( test::dsub( R[ id[ 0 ] ].y, R[ id[ 1 ] ].y ), test::dyadic{} ) &&
                                  test::exactly_equal( test::dsub( R[ id[ 0 ] ].z, R[ id[ 1 ] ].z ), test::dyadic{} );
                ASSERT_EQ( same_point( s, id[ 0 ], id[ 1 ] ), same );
            }
            if ( integer_grid )
            {
                EXPECT_GT( zeros, 50 );
            }
        }

        INSTANTIATE_TEST_SUITE_P( IntegerGridAndRandom, MixedPredicates, ::testing::Values( true, false ) );

        TEST( PointStore, ImplicitMidpointEqualsExplicitPoint )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 2, 0, 0 }, { 1, 0, 0 }, { 1, 5, 0 }, { 1, 0, 7 } };
            point_store s( p );
            const index_t m = s.add_implicit( 0, 1, 0.5 );
            EXPECT_TRUE( same_point( s, m, 2 ) );
            EXPECT_EQ( orient3d( s, 0, m, 3, 4 ), orient3d( s, 0, 2, 3, 4 ) );
            EXPECT_EQ( orient2d_dropped( s, 0, m, 1, 2 ), sign::zero ); // exactly collinear
            EXPECT_EQ( projection_axis( s, 0, m, 1 ), -1 );
        }

        TEST( PointStore, ImplicitPointsNearTheLowerRangeLimit )
        {
            // Tiny coordinates on the finest grid.
            const double s0 = 0x1p-100;
            const std::vector<point3d> p{ { s0, 3 * s0, -s0 },
                                          { 5 * s0, -s0, 2 * s0 },
                                          { -3 * s0, 2 * s0, 7 * s0 },
                                          { 2 * s0, 9 * s0, s0 },
                                          { -s0, -s0, -5 * s0 } };
            point_store s( p );
            std::vector<dpoint> ref;
            for ( const auto& q : p ) ref.push_back( test::to_dpoint( q ) );
            const double t1 = lnc_parameter_step * 3, t2 = 1 - lnc_parameter_step * 5;
            ref.push_back( test::lnc( p[ 0 ], p[ 1 ], t1 ) );
            ref.push_back( test::lnc( p[ 2 ], p[ 3 ], t2 ) );
            ASSERT_NE( s.add_implicit( 0, 1, t1 ), invalid_index );
            ASSERT_NE( s.add_implicit( 2, 3, t2 ), invalid_index );
            const index_t ids[][ 5 ] = { { 5, 6, 0, 2, 4 }, { 0, 1, 5, 3, 6 }, { 6, 5, 4, 3, 2 } };
            for ( const auto& id : ids )
            {
                EXPECT_EQ( to_int( orient3d( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) ),
                           test::dref_orient3d( ref[ id[ 0 ] ], ref[ id[ 1 ] ], ref[ id[ 2 ] ], ref[ id[ 3 ] ] ) );
                EXPECT_EQ( to_int( insphere( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] ) ),
                           test::dref_insphere( ref[ id[ 0 ] ], ref[ id[ 1 ] ], ref[ id[ 2 ] ], ref[ id[ 3 ] ],
                                                ref[ id[ 4 ] ] ) );
            }
        }

        // The filters must give the exact sign or 0.
        struct filter_case
        {
            const char* name;
            double offset;
            bool on_sphere;
        };

        class IntervalFilters : public ::testing::TestWithParam<filter_case>
        {
        };

        TEST_P( IntervalFilters, AreSoundAgainstDyadicReference )
        {
            const filter_case fc = GetParam();
            std::mt19937_64 rng( 99 );
            std::uniform_real_distribution<double> gr( -1.0, 1.0 );
            std::vector<point3d> p( 30 );
            for ( auto& q : p )
            {
                double x = gr( rng ), y = gr( rng ), z = gr( rng );
                if ( fc.on_sphere )
                {
                    const double n = std::sqrt( x * x + y * y + z * z );
                    x /= n;
                    y /= n;
                    z /= n;
                }
                q = { x + fc.offset, y + fc.offset, z + fc.offset };
            }
            point_store s( p );
            std::vector<dpoint> ref;
            for ( const auto& q : p ) ref.push_back( test::to_dpoint( q ) );
            std::uniform_int_distribution<int> pick( 0, 29 );
            std::uniform_int_distribution<int> step( 1, ( 1 << 30 ) - 1 );
            for ( int i = 0; i < 30; ++i )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) );
                // Close to the sphere.
                const double unit = i % 2 == 0 ? lnc_parameter_step : fine_lnc_parameter_step;
                const double t = ( i % 3 == 0 ) ? unit * ( 1 + i ) : step( rng ) * lnc_parameter_step + unit;
                if ( s.add_implicit( a, b, t ) == invalid_index ) continue;
                ref.push_back( test::lnc( p[ a ], p[ b ], t ) );
            }
            for ( int i = 0; i < 10; ++i )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) ),
                           c = static_cast<index_t>( pick( rng ) );
                double t = step( rng ) * lnc_parameter_step * 0.5, u = step( rng ) * lnc_parameter_step * 0.5;
                if ( !quantize_facet_parameters( t, u ) || s.add_facet_point( a, b, c, t, u ) == invalid_index )
                    continue;
                ref.push_back( test::facet_lnc( p[ a ], p[ b ], p[ c ], t, u ) );
            }
            std::uniform_int_distribution<std::size_t> any( 0, ref.size() - 1 );
            int decided = 0, attempted = 0, decided_rounded = 0;
            const int iterations = 3000;
            for ( int it = 0; it < iterations; ++it )
            {
                index_t id[ 5 ];
                for ( auto& x : id ) x = static_cast<index_t>( any( rng ) );
                id[ 4 ] = static_cast<index_t>( p.size() + static_cast<std::size_t>( it ) % ( ref.size() - p.size() ) );
                bool distinct = true; // repeated ids: always undecided
                for ( int i = 0; i < 5; ++i )
                {
                    for ( int j = i + 1; j < 5; ++j ) distinct = distinct && id[ i ] != id[ j ];
                }
                if ( !distinct ) continue;
                ++attempted;
                const auto& R = ref;
                const int fo = detail::orient3d_interval( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] );
                if ( fo != 0 )
                {
                    ASSERT_EQ( fo, test::dref_orient3d( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) )
                        << "it=" << it;
                }
                const int ro = detail::orient3d_rounded( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] );
                if ( ro != 0 )
                {
                    ASSERT_EQ( ro, test::dref_orient3d( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) )
                        << "rounded orient3d it=" << it;
                }
                const int ri = detail::insphere_rounded( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] );
                if ( ri != 0 )
                {
                    ASSERT_EQ( ri, test::dref_insphere( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ],
                                                        R[ id[ 4 ] ] ) )
                        << "rounded insphere it=" << it;
                    ++decided_rounded;
                }
                const int fi = detail::insphere_interval( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] );
                if ( fi != 0 )
                {
                    ASSERT_EQ( fi, test::dref_insphere( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ],
                                                        R[ id[ 4 ] ] ) )
                        << "it=" << it;
                    ++decided;
                }
                ASSERT_EQ(
                    to_int( insphere( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] ) ),
                    test::dref_insphere( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ], R[ id[ 4 ] ] ) );
            }
            if ( !fc.on_sphere )
            {
                EXPECT_GT( decided, attempted * 95 / 100 ) << "filter too weak for generic input";
                EXPECT_GT( decided_rounded, attempted * 90 / 100 ) << "rounded filter too weak for generic input";
            }
        }

        INSTANTIATE_TEST_SUITE_P( Inputs, IntervalFilters,
                                  ::testing::Values( filter_case{ "generic", 0.0, false },
                                                     filter_case{ "translated", 1.0e6, false },
                                                     filter_case{ "sphere", 0.0, true } ),
                                  []( const auto& param_info )
                                  {
                                      return std::string( param_info.param.name );
                                  } );

        TEST( PointStore, DifferenceBoxEnclosesExactDifference )
        {
            std::mt19937_64 rng( 3 );
            std::uniform_real_distribution<double> gr( -1.0, 1.0 );
            std::vector<point3d> p( 20 );
            for ( auto& q : p ) q = { gr( rng ) + 1000.0, gr( rng ) * 1e-3, gr( rng ) * 7.0 };
            point_store s( p );
            std::vector<dpoint> ref;
            for ( const auto& q : p ) ref.push_back( test::to_dpoint( q ) );
            std::uniform_int_distribution<int> pick( 0, 19 );
            std::uniform_int_distribution<int> step( 1, ( 1 << 30 ) - 1 );
            for ( int i = 0; i < 40; ++i )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) );
                const double t = step( rng ) * lnc_parameter_step + ( i % 2 ) * fine_lnc_parameter_step;
                if ( s.add_implicit( a, b, t ) == invalid_index ) continue;
                ref.push_back( test::lnc( p[ a ], p[ b ], t ) );
            }
            const auto le = []( const test::dyadic& x, const test::dyadic& y )
            {
                return test::dsub( y, x ).mant.sign() >= 0;
            };
            for ( std::size_t u = 0; u < ref.size(); ++u )
            {
                for ( std::size_t v = 0; v < ref.size(); ++v )
                {
                    const coordinate_box box =
                        detail::difference_box( s, static_cast<index_t>( u ), static_cast<index_t>( v ) );
                    for ( int k = 0; k < 3; ++k )
                    {
                        const test::dyadic exact = test::dsub( test::coord( ref[ u ], k ), test::coord( ref[ v ], k ) );
                        const auto& iv = box[ static_cast<std::size_t>( k ) ];
                        ASSERT_TRUE( le( test::to_dyadic( iv.lo ), exact ) && le( exact, test::to_dyadic( iv.hi ) ) )
                            << "u=" << u << " v=" << v << " axis " << k;
                    }
                }
            }
        }

        TEST( PointStore, IncircleCoplanarAgreesWithDyadicReference )
        {
            std::mt19937_64 rng( 5 );
            std::uniform_int_distribution<int> gi( -3, 3 );
            // On the plane x + 2y - z = 1.
            std::vector<point3d> p;
            for ( int i = 0; i < 25; ++i )
            {
                const double x = gi( rng ), y = gi( rng );
                p.push_back( { x, y, x + 2 * y - 1 } );
            }
            point_store s( p );
            std::vector<dpoint> ref;
            for ( const auto& q : p ) ref.push_back( test::to_dpoint( q ) );
            std::uniform_int_distribution<int> pick( 0, 24 );
            const double ts[] = { 0.5, 0.25, 0.75, quantize_lnc_parameter( 1.0 / 3.0 ) };
            for ( int i = 0; i < 25; ++i )
            {
                const auto a = static_cast<index_t>( pick( rng ) ), b = static_cast<index_t>( pick( rng ) );
                const double t = ts[ i % 4 ];
                if ( s.add_implicit( a, b, t ) == invalid_index ) continue;
                ref.push_back( test::lnc( p[ a ], p[ b ], t ) );
            }
            std::uniform_int_distribution<std::size_t> any( 0, ref.size() - 1 );
            int zeros = 0, checked = 0;
            for ( int it = 0; it < 3000; ++it )
            {
                index_t id[ 4 ];
                for ( auto& x : id ) x = static_cast<index_t>( any( rng ) );
                if ( projection_axis( s, id[ 0 ], id[ 1 ], id[ 2 ] ) < 0 ) continue; // not collinear
                const int expected =
                    test::dref_incircle_coplanar( ref[ id[ 0 ] ], ref[ id[ 1 ] ], ref[ id[ 2 ] ], ref[ id[ 3 ] ] );
                ASSERT_EQ( to_int( incircle_coplanar( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) ), expected )
                    << "it=" << it;
                zeros += expected == 0;
                ++checked;
            }
            EXPECT_GT( checked, 1000 );
            EXPECT_GT( zeros, 20 );
        }

        TEST( PointStore, FacetPointValidationAndQuantization )
        {
            const std::vector<point3d> p{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 2, 0, 0 } };
            point_store s( p );
            const double q = lnc_parameter_step;
            EXPECT_NE( s.add_facet_point( 0, 1, 2, 0.25, 0.25 ), invalid_index );
            EXPECT_EQ( s.add_facet_point( 0, 1, 3, 0.25, 0.25 ), invalid_index );
            EXPECT_EQ( s.add_facet_point( 0, 1, 2, 0.5, 0.5 ), invalid_index );   // on the edge b-c
            EXPECT_EQ( s.add_facet_point( 0, 1, 2, 0.0, 0.5 ), invalid_index );   // on the edge a-c
            EXPECT_EQ( s.add_facet_point( 0, 1, 2, 0.3, 0.25 ), invalid_index );  // not on the grid
            EXPECT_EQ( s.add_facet_point( 0, 1, 9, 0.25, 0.25 ), invalid_index ); // out of range
            const index_t seg = s.add_implicit( 0, 1, 0.5 );
            EXPECT_EQ( s.add_facet_point( seg, 1, 2, 0.25, 0.25 ), invalid_index ); // corners must be explicit
            double t = 0.3, u = 0.3;
            ASSERT_TRUE( quantize_facet_parameters( t, u ) );
            EXPECT_EQ( std::fmod( t, q ), 0.0 );
            EXPECT_LT( t + u, 1.0 );
            t = 1.0, u = 0.0; // moved inside
            ASSERT_TRUE( quantize_facet_parameters( t, u ) );
            EXPECT_GT( u, 0.0 );
            EXPECT_LT( t + u, 1.0 );
            t = -0.1, u = 0.5;
            EXPECT_FALSE( quantize_facet_parameters( t, u ) );
        }

        TEST( PointStore, BlocksHoldSubsegmentAndSubfacetPoints )
        {
            // The points must be the same as those of the sequential functions.
            const std::vector<point3d> p{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
            point_store seq( p );
            const index_t sa = seq.add_implicit( 0, 1, 0.25 );
            const index_t sb = seq.add_facet_point( 0, 1, 2, 0.25, 0.5 );
            const index_t sc = seq.add_facet_point( 1, 2, 3, 0.25, 0.25 );
            point_store s( p );
            const std::size_t ids[] = { 3, 3 }, segments[] = { 1, 0 }, facets[] = { 1, 1 };
            auto blocks = s.reserve_blocks( ids, segments, facets );
            ASSERT_EQ( blocks.size(), 2u );
            EXPECT_EQ( s.size(), 10u );
            const index_t a = s.add_implicit_in( blocks[ 0 ], 0, 1, 0.25 );
            const index_t b = s.add_facet_point_in( blocks[ 0 ], 0, 1, 2, 0.25, 0.5 );
            EXPECT_EQ( a, 4u );
            EXPECT_EQ( b, 5u );
            EXPECT_EQ( s.add_implicit_in( blocks[ 0 ], 0, 2, 0.5 ), invalid_index );              // no record left
            EXPECT_EQ( s.add_facet_point_in( blocks[ 0 ], 0, 1, 3, 0.25, 0.25 ), invalid_index ); // no record left
            EXPECT_EQ( s.add_explicit_in( blocks[ 0 ], { 0.1, 0.1, 0.1 } ), 6u );
            EXPECT_EQ( s.add_explicit_in( blocks[ 0 ], { 0.2, 0.1, 0.1 } ), invalid_index ); // no id left
            const index_t c = s.add_facet_point_in( blocks[ 1 ], 1, 2, 3, 0.25, 0.25 );
            EXPECT_EQ( c, 7u );
            s.remove_last_in( blocks[ 1 ] );
            EXPECT_EQ( s.kind( 7 ), point_kind::unused );
            EXPECT_EQ( s.add_facet_point_in( blocks[ 1 ], 1, 2, 3, 0.25, 0.25 ), 7u ); // the record is free again
            EXPECT_EQ( s.add_facet_point_in( blocks[ 1 ], 0, 2, 3, 0.25, 0.25 ), invalid_index );
            auto same = [ & ]( index_t x, index_t y )
            {
                EXPECT_EQ( s.kind( x ), seq.kind( y ) );
                EXPECT_EQ( s.approx( x )[ 0 ], seq.approx( y )[ 0 ] );
                EXPECT_EQ( s.approx( x )[ 1 ], seq.approx( y )[ 1 ] );
                EXPECT_EQ( s.approx( x )[ 2 ], seq.approx( y )[ 2 ] );
                EXPECT_EQ( s.approx_error( x ), seq.approx_error( y ) );
            };
            same( a, sa );
            same( b, sb );
            same( 7, sc );
            const auto map = s.compact();
            ASSERT_EQ( s.size(), 8u ); // ids 8 and 9 were not used
            EXPECT_EQ( map[ 8 ], invalid_index );
            EXPECT_EQ( map[ 7 ], 7u );
            EXPECT_EQ( s.segment_point( 4 ).t, 0.25 );
            EXPECT_EQ( s.facet_point_of( 5 ).s, 0.5 );
            EXPECT_EQ( s.facet_point_of( 7 ).a, 1u );
            same( 4, sa );
            same( 5, sb );
            same( 7, sc );
            const index_t d = s.add_implicit( 0, 3, 0.5 );
            EXPECT_EQ( s.segment_point( d ).b, 3u );
            s.pop_back();
            EXPECT_EQ( s.segment_point( 4 ).t, 0.25 );
        }

        TEST( PointStore, InteriorPointsAreSnappedToTheGuaranteedRange )
        {
            point_store s( std::vector<point3d>{ { 0, 0, 0 } } );
            // Below 2^-100, coordinates become 0.
            const index_t a = s.add_explicit( { 1e-200, -1e-40, -1e-20 } );
            ASSERT_NE( a, invalid_index );
            EXPECT_TRUE( s.is_explicit( a ) );
            EXPECT_EQ( s.kind( a ), point_kind::interior );
            EXPECT_EQ( s.approx( a )[ 0 ], 0.0 );
            EXPECT_EQ( s.approx( a )[ 1 ], 0.0 );
            EXPECT_EQ( s.approx( a )[ 2 ], -1e-20 );
            EXPECT_EQ( s.add_explicit( { std::nan( "" ), 0, 0 } ), invalid_index );
            EXPECT_EQ( s.add_explicit( { 1e300, 0, 0 } ), invalid_index );
        }

        TEST( PointStore, AllPointKindsAgainstDyadicReference )
        {
            for ( int mode = 0; mode < 2; ++mode )
            {
                std::mt19937_64 rng( static_cast<std::uint64_t>( 40 + mode ) );
                std::uniform_int_distribution<int> gi( -4, 4 );
                std::uniform_real_distribution<double> gr( -1, 1 );
                auto rnd = [ & ]() -> point3d
                {
                    if ( mode == 0 ) return { double( gi( rng ) ), double( gi( rng ) ), double( gi( rng ) ) };
                    return { gr( rng ), gr( rng ), gr( rng ) };
                };
                std::vector<point3d> input( 16 );
                for ( auto& x : input ) x = rnd();
                point_store s( input );
                std::vector<dpoint> ref;
                for ( const auto& x : input ) ref.push_back( test::to_dpoint( x ) );
                std::vector<index_t> explicit_ids;
                for ( index_t i = 0; i < input.size(); ++i ) explicit_ids.push_back( i );
                std::uniform_int_distribution<int> step( 1, ( 1 << 29 ) - 1 );
                const double grid_t[] = { 0.25, 0.5, 0.125, 0.375 };
                for ( int i = 0; i < 60; ++i )
                {
                    std::uniform_int_distribution<std::size_t> pick( 0, explicit_ids.size() - 1 );
                    const index_t a = explicit_ids[ pick( rng ) ], b = explicit_ids[ pick( rng ) ],
                                  c = explicit_ids[ pick( rng ) ];
                    const int kind = i % 3;
                    if ( kind == 0 )
                    {
                        const double t = mode == 0
                                             ? grid_t[ i % 4 ]
                                             : step( rng ) * lnc_parameter_step + ( i % 2 ) * fine_lnc_parameter_step;
                        const index_t v = s.add_implicit( a, b, t );
                        if ( v != invalid_index ) ref.push_back( test::lnc( s.approx( a ), s.approx( b ), t ) );
                    }
                    else if ( kind == 1 )
                    {
                        double t = mode == 0 ? grid_t[ i % 4 ] : step( rng ) * lnc_parameter_step * 0.5;
                        double u = mode == 0 ? grid_t[ ( i + 1 ) % 4 ] : step( rng ) * lnc_parameter_step * 0.5;
                        if ( !quantize_facet_parameters( t, u ) ) continue;
                        const index_t v = s.add_facet_point( a, b, c, t, u );
                        if ( v != invalid_index )
                            ref.push_back( test::facet_lnc( s.approx( a ), s.approx( b ), s.approx( c ), t, u ) );
                    }
                    else
                    {
                        const point3d x = rnd();
                        const index_t v = s.add_explicit( x );
                        ASSERT_NE( v, invalid_index );
                        ref.push_back( test::to_dpoint( s.approx( v ) ) );
                        explicit_ids.push_back( v );
                    }
                    ASSERT_EQ( ref.size(), s.size() );
                }
                std::uniform_int_distribution<std::size_t> any( 0, s.size() - 1 );
                int facets_used = 0;
                for ( int it = 0; it < 4000; ++it )
                {
                    index_t id[ 5 ];
                    for ( auto& x : id ) x = static_cast<index_t>( any( rng ) );
                    for ( index_t x : id ) facets_used += s.kind( x ) == point_kind::facet;
                    const auto& R = ref;
                    ASSERT_EQ( to_int( orient3d( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) ),
                               test::dref_orient3d( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) )
                        << "mode " << mode << " it " << it;
                    ASSERT_EQ(
                        to_int( insphere( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ], id[ 4 ] ) ),
                        test::dref_insphere( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ], R[ id[ 4 ] ] ) )
                        << "mode " << mode << " it " << it;
                    if ( projection_axis( s, id[ 0 ], id[ 1 ], id[ 2 ] ) >= 0 &&
                         test::dref_orient3d( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) == 0 )
                    {
                        ASSERT_EQ(
                            to_int( incircle_coplanar( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) ),
                            test::dref_incircle_coplanar( R[ id[ 0 ] ], R[ id[ 1 ] ], R[ id[ 2 ] ], R[ id[ 3 ] ] ) );
                    }
                    ASSERT_EQ( same_point( s, id[ 0 ], id[ 1 ] ),
                               test::dsub( R[ id[ 0 ] ].x, R[ id[ 1 ] ].x ).mant.sign() == 0 &&
                                   test::dsub( R[ id[ 0 ] ].y, R[ id[ 1 ] ].y ).mant.sign() == 0 &&
                                   test::dsub( R[ id[ 0 ] ].z, R[ id[ 1 ] ].z ).mant.sign() == 0 );
                    const coordinate_box box = detail::difference_box( s, id[ 0 ], id[ 1 ] );
                    for ( int k = 0; k < 3; ++k )
                    {
                        const test::dyadic exact =
                            test::dsub( test::coord( R[ id[ 0 ] ], k ), test::coord( R[ id[ 1 ] ], k ) );
                        const auto& iv = box[ static_cast<std::size_t>( k ) ];
                        ASSERT_LE( test::dsub( test::to_dyadic( iv.lo ), exact ).mant.sign(), 0 );
                        ASSERT_GE( test::dsub( test::to_dyadic( iv.hi ), exact ).mant.sign(), 0 );
                    }
                }
                EXPECT_GT( facets_used, 500 ) << "mode " << mode;
            }
        }

        // Points on z = 0, on x + y + 2 z = 1 and on z = 2^-70 x: the filters cannot tell
        // the first and the last apart.
        TEST( PointStore, Orient3dOfPointsOnInputPlanesAgainstDyadicReference )
        {
            std::mt19937_64 rng( 77 );
            std::uniform_int_distribution<int> gi( -6, 6 );
            std::vector<point3d> input;
            for ( int i = 0; i < 12; ++i ) input.push_back( { double( gi( rng ) ), double( gi( rng ) ), 0.0 } );
            for ( int i = 0; i < 12; ++i )
            {
                const double x = gi( rng ), y = gi( rng );
                input.push_back( { x, y, ( 1.0 - x - y ) / 2.0 } );
            }
            for ( int i = 0; i < 12; ++i )
            {
                const double x = gi( rng ), y = gi( rng );
                input.push_back( { x, y, std::ldexp( x, -70 ) } );
            }
            point_store s( input );
            std::vector<dpoint> ref;
            for ( const auto& x : input ) ref.push_back( test::to_dpoint( x ) );
            std::uniform_int_distribution<int> plane_pick( 0, 2 ), vertex_pick( 0, 11 );
            std::uniform_int_distribution<int> step( 1, ( 1 << 28 ) - 1 );
            for ( int i = 0; i < 120; ++i )
            {
                const int pl = plane_pick( rng );
                const index_t a = static_cast<index_t>( 12 * pl + vertex_pick( rng ) );
                const index_t b = static_cast<index_t>( 12 * pl + vertex_pick( rng ) );
                const index_t c = static_cast<index_t>( 12 * pl + vertex_pick( rng ) );
                if ( i % 4 == 0 )
                {
                    const double t = step( rng ) * lnc_parameter_step;
                    const index_t v = s.add_implicit( a, b, t );
                    if ( v != invalid_index ) ref.push_back( test::lnc( s.approx( a ), s.approx( b ), t ) );
                }
                else if ( i % 4 == 3 && pl == 0 )
                {
                    const index_t v = s.add_explicit( { gi( rng ) * 0.375, gi( rng ) * 0.625, 0.0 } );
                    ASSERT_NE( v, invalid_index );
                    ref.push_back( test::to_dpoint( s.approx( v ) ) );
                }
                else
                {
                    double t = step( rng ) * lnc_parameter_step * 0.5;
                    double u = step( rng ) * lnc_parameter_step * 0.5;
                    if ( !quantize_facet_parameters( t, u ) ) continue;
                    const index_t v = s.add_facet_point( a, b, c, t, u );
                    if ( v != invalid_index )
                        ref.push_back( test::facet_lnc( s.approx( a ), s.approx( b ), s.approx( c ), t, u ) );
                }
                ASSERT_EQ( ref.size(), s.size() );
            }
            std::uniform_int_distribution<std::size_t> any( 0, s.size() - 1 );
            // On z = 0 or z = 2^-70 x.
            std::vector<index_t> near_planes;
            for ( index_t v = 0; v < s.size(); ++v )
                if ( std::abs( s.approx( v )[ 2 ] ) < 1e-6 ) near_planes.push_back( v );
            std::uniform_int_distribution<std::size_t> near( 0, near_planes.size() - 1 );
            int zero = 0, nonzero_with_implicit = 0;
            for ( int it = 0; it < 40000; ++it )
            {
                index_t id[ 4 ];
                for ( auto& x : id ) x = static_cast<index_t>( it % 2 ? any( rng ) : near_planes[ near( rng ) ] );
                const int expected =
                    test::dref_orient3d( ref[ id[ 0 ] ], ref[ id[ 1 ] ], ref[ id[ 2 ] ], ref[ id[ 3 ] ] );
                ASSERT_EQ( to_int( orient3d( s, id[ 0 ], id[ 1 ], id[ 2 ], id[ 3 ] ) ), expected ) << "it " << it;
                bool implicit = false;
                for ( index_t x : id ) implicit = implicit || !s.is_explicit( x );
                zero += expected == 0 && implicit;
                nonzero_with_implicit += expected != 0 && implicit;
            }
            EXPECT_GT( zero, 2000 );
            EXPECT_GT( nonzero_with_implicit, 2000 );
        }
    } // namespace
} // namespace tetramesh::geometry
