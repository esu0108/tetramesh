#include "meshes.hpp"
#include "tetramesh/geometry/location.hpp"

#include <gtest/gtest.h>

#include <random>
#include <vector>

namespace tetramesh::geometry
{
    namespace
    {
        std::vector<point3d> points_of( const test::mesh& m )
        {
            std::vector<point3d> p;
            for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
                p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
            return p;
        }
        std::vector<std::array<index_t, 3>> tris_of( const test::mesh& m )
        {
            std::vector<std::array<index_t, 3>> t;
            for ( std::size_t i = 0; i < m.tris.size(); i += 3 )
                t.push_back( { m.tris[ i ], m.tris[ i + 1 ], m.tris[ i + 2 ] } );
            return t;
        }

        TEST( LocateInTriangle, AllFaceTypes2d )
        {
            const point2d a{ 0, 0 }, b{ 4, 0 }, c{ 0, 4 };
            auto loc = locate_in_triangle( point2d{ 1, 1 }, a, b, c );
            EXPECT_TRUE( loc.strictly_inside( 3 ) );
            EXPECT_EQ( loc.dimension_of_face(), 2 );

            loc = locate_in_triangle( point2d{ 2, 0 }, a, b, c ); // edge ab
            EXPECT_TRUE( loc.inside );
            EXPECT_EQ( loc.support, 0b011 );

            loc = locate_in_triangle( point2d{ 2, 2 }, a, b, c ); // edge bc
            EXPECT_EQ( loc.support, 0b110 );

            loc = locate_in_triangle( c, a, b, c );
            EXPECT_EQ( loc.support, 0b100 );
            EXPECT_EQ( loc.dimension_of_face(), 0 );

            loc = locate_in_triangle( point2d{ 3, 3 }, a, b, c );
            EXPECT_FALSE( loc.inside );
            EXPECT_EQ( loc.dimension_of_face(), -1 );

            // Clockwise.
            EXPECT_EQ( locate_in_triangle( point2d{ 2, 0 }, a, c, b ).support, 0b101 );
            EXPECT_TRUE( locate_in_triangle( point2d{ 1, 1 }, a, c, b ).strictly_inside( 3 ) );
        }

        TEST( LocateInTriangle, ThreeDimensional )
        {
            const point3d a{ 0, 0, 1 }, b{ 1, 0, 0 }, c{ 0, 1, 0 }; // plane x + y + z = 1
            EXPECT_TRUE( locate_in_triangle( point3d{ 0.25, 0.25, 0.5 }, a, b, c ).strictly_inside( 3 ) );
            EXPECT_EQ( locate_in_triangle( point3d{ 0.5, 0.5, 0 }, a, b, c ).support, 0b110 );
            // Off the plane by one ulp.
            EXPECT_FALSE( locate_in_triangle( point3d{ 0.25, 0.25, 0.5 + 0x1p-53 }, a, b, c ).inside );
        }

        TEST( LocateInTetrahedron, AllFaceTypesAndOrientations )
        {
            const point3d v[ 4 ] = { { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 4 } };
            for ( bool flip : { false, true } )
            {
                const point3d& b = flip ? v[ 2 ] : v[ 1 ];
                const point3d& c = flip ? v[ 1 ] : v[ 2 ];
                // Vertices 1 and 2 are swapped when flipped.
                auto remap = [ flip ]( unsigned m ) -> unsigned
                {
                    if ( !flip ) return m;
                    const unsigned b1 = ( m >> 1 ) & 1u, b2 = ( m >> 2 ) & 1u;
                    return ( m & 0b1001u ) | ( b1 << 2 ) | ( b2 << 1 );
                };
                EXPECT_TRUE( locate_in_tetrahedron( { 1, 1, 1 }, v[ 0 ], b, c, v[ 3 ] ).strictly_inside( 4 ) );
                EXPECT_EQ( locate_in_tetrahedron( { 1, 1, 0 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b0111 ) ); // face z = 0
                EXPECT_EQ( locate_in_tetrahedron( { 2, 0, 0 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b0011 ) ); // edge 0-1
                EXPECT_EQ( locate_in_tetrahedron( { 0, 0, 4 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b1000 ) ); // vertex 3
                EXPECT_EQ( locate_in_tetrahedron( { 1, 1, 2 }, v[ 0 ], b, c, v[ 3 ] ).support,
                           remap( 0b1110 ) ); // x + y + z = 4
                EXPECT_FALSE( locate_in_tetrahedron( { 2, 2, 1 }, v[ 0 ], b, c, v[ 3 ] ).inside );
                EXPECT_FALSE( locate_in_tetrahedron( { -0x1p-60, 1, 1 }, v[ 0 ], b, c, v[ 3 ] ).inside );
            }
        }

        polyhedron_location expected_from_tet( const simplex_location& l )
        {
            if ( !l.inside ) return polyhedron_location::outside;
            return l.strictly_inside( 4 ) ? polyhedron_location::inside : polyhedron_location::on_boundary;
        }

        TEST( LocateInPolyhedron, TetrahedronMatchesSimplexLocationOnDegenerateGrid )
        {
            // These points force degenerate probes.
            const auto m = test::tetrahedron_mesh();
            const auto pts = points_of( m );
            const auto tris = tris_of( m );
            for ( int i = -2; i <= 10; ++i )
                for ( int j = -2; j <= 10; ++j )
                    for ( int k = -2; k <= 10; ++k )
                    {
                        const point3d p{ i / 8.0, j / 8.0, k / 8.0 };
                        const auto expected =
                            expected_from_tet( locate_in_tetrahedron( p, pts[ 0 ], pts[ 1 ], pts[ 2 ], pts[ 3 ] ) );
                        ASSERT_EQ( locate_in_polyhedron( p, pts, tris ), expected ) << i << " " << j << " " << k;
                    }
        }

        TEST( LocateInPolyhedron, CubeFaceEdgeVertexAndInterior )
        {
            const auto m = test::box_mesh();
            const auto pts = points_of( m );
            const auto tris = tris_of( m );
            EXPECT_EQ( locate_in_polyhedron( { 0.5, 0.5, 0.5 }, pts, tris ), polyhedron_location::inside );
            EXPECT_EQ( locate_in_polyhedron( { 0.25, 0.25, 0.25 }, pts, tris ),
                       polyhedron_location::inside ); // on a diagonal
            EXPECT_EQ( locate_in_polyhedron( { 0.5, 0.5, 1.0 }, pts, tris ), polyhedron_location::on_boundary );
            EXPECT_EQ( locate_in_polyhedron( { 1.0, 0.5, 1.0 }, pts, tris ), polyhedron_location::on_boundary );
            EXPECT_EQ( locate_in_polyhedron( { 1.0, 1.0, 1.0 }, pts, tris ), polyhedron_location::on_boundary );
            EXPECT_EQ( locate_in_polyhedron( { 0.5, 0.5, 1.0 + 0x1p-52 }, pts, tris ), polyhedron_location::outside );
            EXPECT_EQ( locate_in_polyhedron( { 0.5, 0.5, 1.0 - 0x1p-53 }, pts, tris ), polyhedron_location::inside );
        }

        TEST( LocateInPolyhedron, DegenerateProbesAreDetectedAndRetried )
        {
            const auto m = test::box_mesh();
            const auto pts = points_of( m );
            const auto tris = tris_of( m );
            const point3d p{ 0.5, 0.5, 0.5 };
            const point3d generic{ 2.5, 0.7, 0.3 };
            // Through a vertex, an edge and a diagonal.
            for ( const point3d& bad :
                  { point3d{ 2.5, 2.5, 2.5 }, point3d{ 2.5, 2.5, 0.5 }, point3d{ 2.0, 0.5, 0.5 } } )
            {
                const point3d probes[ 2 ] = { bad, generic };
                const auto r = detail::locate_in_polyhedron_with_probes( p, pts, tris, probes );
                EXPECT_EQ( r.location, polyhedron_location::inside );
                EXPECT_EQ( r.probes_used, 2 ) << "degenerate probe was not rejected";
            }
            const point3d only_bad[ 1 ] = { point3d{ 2.5, 2.5, 2.5 } };
            EXPECT_EQ( detail::locate_in_polyhedron_with_probes( p, pts, tris, only_bad ).location,
                       polyhedron_location::undetermined );
            const point3d only_good[ 1 ] = { generic };
            EXPECT_EQ( detail::locate_in_polyhedron_with_probes( p, pts, tris, only_good ).probes_used, 1 );
        }

        TEST( LocateInPolyhedron, HollowBoxCavityIsOutside )
        {
            const auto m = test::hollow_box_mesh();
            const auto pts = points_of( m );
            const auto tris = tris_of( m );
            EXPECT_EQ( locate_in_polyhedron( { 1.5, 1.5, 1.5 }, pts, tris ), polyhedron_location::outside );
            EXPECT_EQ( locate_in_polyhedron( { 0.5, 1.5, 1.5 }, pts, tris ), polyhedron_location::inside );
            EXPECT_EQ( locate_in_polyhedron( { 1.0, 1.5, 1.5 }, pts, tris ), polyhedron_location::on_boundary );
        }

        TEST( LocateInPolyhedron, SphereRandomPoints )
        {
            const auto m = test::uv_sphere_mesh( 16, 32 );
            const auto pts = points_of( m );
            const auto tris = tris_of( m );
            std::mt19937_64 rng( 21 );
            std::uniform_real_distribution<double> u( -1.3, 1.3 );
            int checked = 0;
            for ( int it = 0; it < 400; ++it )
            {
                const point3d p{ u( rng ), u( rng ), u( rng ) };
                const double r2 = p[ 0 ] * p[ 0 ] + p[ 1 ] * p[ 1 ] + p[ 2 ] * p[ 2 ];
                if ( r2 < 0.85 * 0.85 )
                {
                    EXPECT_EQ( locate_in_polyhedron( p, pts, tris ), polyhedron_location::inside );
                    ++checked;
                }
                else if ( r2 > 1.0001 )
                {
                    EXPECT_EQ( locate_in_polyhedron( p, pts, tris ), polyhedron_location::outside );
                    ++checked;
                }
            }
            EXPECT_GT( checked, 300 );
        }
    } // namespace
} // namespace tetramesh::geometry
