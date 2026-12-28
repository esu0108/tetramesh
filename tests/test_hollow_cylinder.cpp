#include "det_math.hpp"
#include "meshes.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        // Electrodes on the outer side of a hollow cylinder with n corners.
        struct hollow_cylinder
        {
            int n;
            double outer, inner, height;
            int electrodes;
            double electrode_height, electrode_width;
        };

        // Seeds other than 0 move the coordinates by the last bit of 0.1 or not at all.
        test::mesh with_electrodes( const hollow_cylinder& c, unsigned seed )
        {
            std::mt19937 random( seed );
            test::mesh m;
            for ( const double radius : { c.outer, c.inner } )
                for ( const double z : { -0.5 * c.height, 0.5 * c.height } )
                    for ( int i = 0; i < c.n; ++i )
                    {
                        const auto [ sine, cosine ] = test::sin_cos_turns( static_cast<double>( i ) / c.n );
                        for ( const double x : { radius * cosine, radius * sine, z } )
                            m.coords.push_back( seed == 0 ? x : x + ( static_cast<int>( random() % 3 ) - 1 ) * 0x1p-56 );
                    }
            const auto n = static_cast<index_t>( c.n );
            const auto quadrilateral = [ & ]( index_t p, index_t q, index_t r, index_t s )
            {
                m.tris.insert( m.tris.end(), { p, q, r, p, r, s } );
            };
            for ( index_t i = 0; i < n; ++i )
            {
                const index_t j = ( i + 1 ) % n;
                quadrilateral( i, j, n + j, n + i );
                quadrilateral( 2 * n + i, 3 * n + i, 3 * n + j, 2 * n + j );
                quadrilateral( i, 2 * n + i, 2 * n + j, j );
                quadrilateral( n + i, n + j, 3 * n + j, 3 * n + i );
            }
            std::vector<imprint_area> areas;
            for ( int e = 0; e < c.electrodes; ++e )
            {
                const auto [ sine, cosine ] = test::sin_cos_turns( ( e + 0.5 ) / c.electrodes );
                std::vector<std::array<double, 3>> corners;
                for ( const auto& [ u, v ] : { std::pair{ -0.5, -0.5 }, { 0.5, -0.5 }, { 0.5, 0.5 }, { -0.5, 0.5 } } )
                    corners.push_back( { c.outer * cosine - u * c.electrode_width * sine,
                                         c.outer * sine + u * c.electrode_width * cosine, v * c.electrode_height } );
                areas.push_back( { { prism_volume( corners, 0.1 * c.outer ).value() }, e + 1 } );
            }
            const auto r = imprint( m.view(), areas ).value();
            return { r.surface.coordinates, r.surface.triangles, {} };
        }

        // The long, narrow quadrilaterals inside need about one point for each side of the cylinder.
        // Many of their corners lie on a common sphere, so that rounding decides the signs.
        TEST( HollowCylinder, LongNarrowFacesNeedFewPoints )
        {
            const hollow_cylinder shapes[] = { { 96, 0.1, 0.0527, 0.1853, 8, 0.0336, 0.0294 },
                                               { 88, 0.1, 0.0824, 0.2769, 8, 0.0711, 0.0327 },
                                               { 120, 0.1, 0.0581, 0.2024, 8, 0.0434, 0.0319 } };
            generate_options o;
            for ( const hollow_cylinder& c : shapes )
                for ( const unsigned seed : { 0u, 1u, 2u } )
                {
                    const auto r = generate( with_electrodes( c, seed ).view(), o );
                    ASSERT_TRUE( r ) << r.error().message;
                    EXPECT_LT( 2 * r->statistics.steiner_points, 3 * static_cast<unsigned>( c.n ) )
                        << c.n << " " << seed;
                }
        }

        // Many quadrilaterals between opposite sides are flat and have their corners on a circle, up
        // to rounding. The spheres on both sides must not ask for different diagonals.
        TEST( HollowCylinder, DiagonalsAreNotFlippedBackAndForth )
        {
            const hollow_cylinder c{ 56, 0.1, 0.0745, 0.0908, 24, 0.0223, 0.0088 };
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = 0.01;
            for ( const unsigned seed : { 1u, 5u, 9u } )
            {
                const auto r = generate( test::tilted( with_electrodes( c, seed ) ).view(), o );
                ASSERT_TRUE( r ) << r.error().message;
                EXPECT_LT( r->statistics.refinement.flips, 2 * r->mesh.tetrahedra.size() / 4 ) << seed;
            }
        }

        TEST( HollowCylinder, LastDigitsHardlyChangeTheMesh )
        {
            const hollow_cylinder c{ 40, 0.1, 0.073, 0.1659, 16, 0.058, 0.0132 };
            generate_options o;
            o.refinement.enabled = true;
            o.optimization.enabled = true;
            o.refinement.size.global_size = 0.02;
            std::size_t least = SIZE_MAX, most = 0;
            for ( const unsigned seed : { 0u, 1u, 2u, 3u } )
            {
                const auto r = generate( with_electrodes( c, seed ).view(), o );
                ASSERT_TRUE( r ) << r.error().message;
                least = std::min( least, r->mesh.tetrahedra.size() );
                most = std::max( most, r->mesh.tetrahedra.size() );
            }
            EXPECT_LT( most, least + least / 5 );
        }
    } // namespace
} // namespace tetramesh
