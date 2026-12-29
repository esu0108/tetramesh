#include "det_math.hpp"
#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using vec = std::array<double, 3>;

        vec scaled_to( const vec& p, double length )
        {
            const double s = length / std::sqrt( p[ 0 ] * p[ 0 ] + p[ 1 ] * p[ 1 ] + p[ 2 ] * p[ 2 ] );
            return { s * p[ 0 ], s * p[ 1 ], s * p[ 2 ] };
        }

        // An icosahedron, refined and moved to the sphere of radius 1.
        test::mesh sphere( int levels )
        {
            const double g = 0.5 + 0.5 * std::sqrt( 5.0 );
            std::vector<vec> points{ { -1, g, 0 }, { 1, g, 0 }, { -1, -g, 0 }, { 1, -g, 0 },
                                     { 0, -1, g }, { 0, 1, g }, { 0, -1, -g }, { 0, 1, -g },
                                     { g, 0, -1 }, { g, 0, 1 }, { -g, 0, -1 }, { -g, 0, 1 } };
            for ( vec& p : points ) p = scaled_to( p, 1 );
            std::vector<index_t> triangles{ 0, 11, 5,  0, 5,  1, 0, 1, 7, 0, 7,  10, 0, 10, 11, 1, 5, 9, 5, 11,
                                            4, 11, 10, 2, 10, 7, 6, 7, 1, 8, 3,  9,  4, 3,  4,  2, 3, 2, 6, 3,
                                            6, 8,  3,  8, 9,  4, 9, 5, 2, 4, 11, 6,  2, 10, 8,  6, 7, 9, 8, 1 };
            for ( int level = 0; level < levels; ++level )
            {
                std::map<std::pair<index_t, index_t>, index_t> middles;
                const auto middle = [ & ]( index_t a, index_t b )
                {
                    const auto [ entry, is_new ] =
                        middles.emplace( std::minmax( a, b ), static_cast<index_t>( points.size() ) );
                    if ( is_new )
                    {
                        const vec &p = points[ a ], &q = points[ b ];
                        points.push_back( scaled_to( { p[ 0 ] + q[ 0 ], p[ 1 ] + q[ 1 ], p[ 2 ] + q[ 2 ] }, 1 ) );
                    }
                    return entry->second;
                };
                std::vector<index_t> next;
                for ( std::size_t t = 0; t < triangles.size(); t += 3 )
                {
                    const index_t a = triangles[ t ], b = triangles[ t + 1 ], c = triangles[ t + 2 ];
                    const index_t ab = middle( a, b ), bc = middle( b, c ), ca = middle( c, a );
                    next.insert( next.end(), { a, ab, ca, b, bc, ab, c, ca, bc, ab, bc, ca } );
                }
                triangles = std::move( next );
            }
            test::mesh m;
            for ( const vec& p : points ) m.coords.insert( m.coords.end(), p.begin(), p.end() );
            m.tris = std::move( triangles );
            return m;
        }

        // A rotation around the diagonal of the axes. Its rounding moves the corners of flat faces.
        vec tilted( const vec& p, double turns )
        {
            const auto [ sine, cosine ] = test::sin_cos_turns( turns );
            const double along = ( 1 - cosine ) / 3, across = sine / std::sqrt( 3.0 );
            vec r{};
            for ( std::size_t i = 0; i < 3; ++i )
                r[ i ] = ( cosine + along ) * p[ i ] + ( along - across ) * p[ ( i + 1 ) % 3 ] +
                         ( along + across ) * p[ ( i + 2 ) % 3 ];
            return r;
        }

        // A tilted ellipsoid with round electrodes all around it.
        surface_mesh with_electrodes( unsigned seed )
        {
            std::mt19937 random( seed );
            const auto between = [ & ]( double low, double high )
            {
                return low + ( high - low ) * static_cast<double>( random() ) / 4294967296.0;
            };
            const vec axes{ between( 0.07, 0.13 ), between( 0.07, 0.13 ), between( 0.07, 0.15 ) };
            test::mesh m = sphere( 3 );
            const double turns = between( 0, 1 );
            for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
            {
                const vec p{ axes[ 0 ] * m.coords[ i ], axes[ 1 ] * m.coords[ i + 1 ], axes[ 2 ] * m.coords[ i + 2 ] };
                std::ranges::copy( tilted( p, turns ), m.coords.begin() + static_cast<std::ptrdiff_t>( i ) );
            }

            const int count = 8 << random() % 3;
            const double radius = between( 0.004, 0.008 );
            std::vector<imprint_area> areas;
            for ( int e = 0; e < count; ++e )
            {
                const auto [ sine, cosine ] = test::sin_cos_turns( ( e + between( 0, 0.02 ) ) / count );
                const vec center{ axes[ 0 ] * cosine, axes[ 1 ] * sine, 0 };
                const vec outward{ cosine / axes[ 0 ], sine / axes[ 1 ], 0 };
                areas.push_back(
                    { { cylinder_volume( tilted( center, turns ), tilted( outward, turns ), radius, 0.012, 16 )
                            .value() },
                      e + 1 } );
            }
            return imprint( m.view(), areas ).value().surface;
        }

        // The electrodes leave small triangles beside folds that are nearly flat.
        TEST( SmoothBodies, ElectrodesDoNotMakeTheSignsContradict )
        {
            for ( unsigned seed = 0; seed < 40; ++seed )
            {
                const auto r = generate( with_electrodes( seed ).view(), {} );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_FALSE( r->statistics.exact_fallback ) << seed;
            }
        }

        // A unit cube whose top is an uneven grid of n x n squares, higher in the middle by twice the
        // height.
        test::mesh domed_block( index_t n, double height, unsigned seed )
        {
            std::mt19937 random( seed );
            test::mesh m;
            const auto corner = [ & ]( double x, double y, double z )
            {
                m.coords.insert( m.coords.end(), { x, y, z } );
            };
            const auto near = [ & ]( index_t i, bool inner )
            {
                const double shift = inner ? 0.6 * ( static_cast<double>( random() ) / 4294967296.0 - 0.5 ) : 0;
                return ( i + shift ) / n;
            };
            for ( index_t j = 0; j <= n; ++j )
                for ( index_t i = 0; i <= n; ++i )
                {
                    const bool inner = i > 0 && j > 0 && i < n && j < n;
                    const double x = near( i, inner ), y = near( j, inner );
                    const double u = 2 * x - 1, v = 2 * y - 1;
                    corner( x, y, 1 - height * ( u * u + v * v ) );
                }
            const index_t b = ( n + 1 ) * ( n + 1 ); // the corners at the bottom
            for ( const double y : { 0.0, 1.0 } )
                for ( const double x : { 0.0, 1.0 } ) corner( x, y, 0 );

            const auto top = [ n ]( index_t i, index_t j )
            {
                return j * ( n + 1 ) + i;
            };
            const auto triangle = [ & ]( index_t p, index_t q, index_t r )
            {
                m.tris.insert( m.tris.end(), { p, q, r } );
            };
            for ( index_t j = 0; j < n; ++j )
                for ( index_t i = 0; i < n; ++i )
                {
                    const index_t p = top( i, j ), q = top( i + 1, j ), r = top( i + 1, j + 1 ), s = top( i, j + 1 );
                    const bool other_diagonal = random() % 2 == 0;
                    triangle( p, q, other_diagonal ? s : r );
                    triangle( other_diagonal ? q : p, r, s );
                }
            for ( index_t i = 0; i < n; ++i )
            {
                triangle( b, top( i + 1, 0 ), top( i, 0 ) );
                triangle( b + 3, top( i, n ), top( i + 1, n ) );
                triangle( b + 2, top( 0, i ), top( 0, i + 1 ) );
                triangle( b + 1, top( n, i + 1 ), top( n, i ) );
            }
            triangle( b, b + 1, top( n, 0 ) );
            triangle( b + 3, b + 2, top( 0, n ) );
            triangle( b + 2, b, top( 0, 0 ) );
            triangle( b + 1, b + 3, top( n, n ) );
            triangle( b, b + 3, b + 1 );
            triangle( b, b + 2, b + 3 );
            return m;
        }

        // Its top is merged into planes that are curved. When a point is inserted, the tetrahedra to
        // replace can touch each other at an edge only.
        TEST( SmoothBodies, NearlyFlatDomesDoNotMakeTheSignsContradict )
        {
            for ( unsigned seed = 0; seed < 60; ++seed )
            {
                const auto r = generate( domed_block( 4, 3e-7, seed ).view(), {} );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_FALSE( r->statistics.exact_fallback ) << seed;
            }
        }
    } // namespace
} // namespace tetramesh
