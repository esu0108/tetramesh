#include "meshes.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/vec3.hpp"

#include <tetramesh/generate.hpp>
#include <tetramesh/repair.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace tetramesh
{
    namespace
    {
        // The enclosed volume, positive for normals pointing out.
        double volume( const surface_mesh_view& m )
        {
            double sum = 0;
            for ( std::size_t t = 0; t < m.triangles.size(); t += 3 )
                sum += geometry::dot( geometry::point_at( m.coordinates, m.triangles[ t ] ),
                                      geometry::cross( geometry::point_at( m.coordinates, m.triangles[ t + 1 ] ),
                                                       geometry::point_at( m.coordinates, m.triangles[ t + 2 ] ) ) ) /
                       6;
            return sum;
        }

        // Every triangle with vertices of its own, moved by up to `noise`.
        test::mesh torn( const test::mesh& m, double noise, unsigned seed = 1 )
        {
            std::mt19937_64 random( seed );
            std::uniform_real_distribution<double> shift( -noise, noise );
            test::mesh out;
            for ( std::size_t i = 0; i < m.tris.size(); i += 3 )
            {
                index_t v[ 3 ];
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const auto p = geometry::point_at( m.coords, m.tris[ i + k ] );
                    v[ k ] =
                        out.add_vertex( p[ 0 ] + shift( random ), p[ 1 ] + shift( random ), p[ 2 ] + shift( random ) );
                }
                out.add_triangle( v[ 0 ], v[ 1 ], v[ 2 ] );
            }
            return out;
        }

        void remove_triangle( test::mesh& m, std::size_t t )
        {
            const auto at = m.tris.begin() + static_cast<std::ptrdiff_t>( 3 * t );
            m.tris.erase( at, at + 3 );
        }

        repair_result repair_ok( const surface_mesh_view& m, const repair_options& options = {} )
        {
            auto r = repair_surface( m, options );
            EXPECT_TRUE( r ) << ( r ? "" : r.error().message );
            if ( !r ) return {};
            EXPECT_TRUE( r->remaining.is_valid() )
                << ( r->remaining.is_valid() ? "" : to_error( r->remaining ).message );
            return std::move( *r );
        }
    } // namespace

    TEST( Repair, KeepsAValidSurface )
    {
        auto m = test::hollow_box_mesh();
        std::vector<std::int32_t> ids( m.tris.size() / 3 );
        for ( std::size_t t = 0; t < ids.size(); ++t ) ids[ t ] = static_cast<std::int32_t>( t );
        surface_mesh_view v = m.view();
        v.surface_ids = ids;
        repair_options o;
        o.tolerance = 0.1;
        const auto r = repair_ok( v, o );
        EXPECT_EQ( r.surface.coordinates, m.coords );
        EXPECT_EQ( r.surface.triangles, m.tris );
        EXPECT_EQ( r.surface.surface_ids, ids );
        for ( std::size_t t = 0; t < ids.size(); ++t ) EXPECT_EQ( r.triangle_sources[ t ], t );
        for ( std::size_t i = 0; i < r.vertex_sources.size(); ++i ) EXPECT_EQ( r.vertex_sources[ i ], i );
    }

    TEST( Repair, JoinsSeparateTriangles )
    {
        const auto sphere = test::uv_sphere_mesh( 12, 20 );
        const auto exact = repair_ok( torn( sphere, 0 ).view() );
        EXPECT_EQ( exact.surface.coordinates.size(), sphere.coords.size() );
        EXPECT_NEAR( volume( exact.surface.view() ), volume( sphere.view() ), 1e-12 );
        repair_options o;
        o.tolerance = 0.01;
        const auto near = repair_ok( torn( sphere, 0.002 ).view(), o );
        EXPECT_EQ( near.surface.coordinates.size(), sphere.coords.size() );
        EXPECT_EQ( near.surface.triangles.size(), sphere.tris.size() );
        EXPECT_NEAR( volume( near.surface.view() ), volume( sphere.view() ), 0.02 );
        EXPECT_EQ( near.counts.filled_holes, 0u );
    }

    TEST( Repair, RemovesDegenerateAndDuplicateTriangles )
    {
        auto m = test::box_mesh();
        const std::size_t valid = m.tris.size();
        m.add_triangle( 0, 1, 1 );
        m.add_triangle( m.tris[ 0 ], m.tris[ 1 ], m.tris[ 2 ] );
        m.add_triangle( m.tris[ 3 ], m.tris[ 5 ], m.tris[ 4 ] ); // reversed
        const index_t middle = m.add_vertex( 0.5, 0, 0 );
        m.add_triangle( 0, middle, 1 );
        const index_t nan = m.add_vertex( std::numeric_limits<double>::quiet_NaN(), 0, 0 );
        m.add_triangle( 0, 1, nan );
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.removed_triangles, 5u );
        EXPECT_EQ( r.surface.triangles.size(), valid );
        EXPECT_NEAR( volume( r.surface.view() ), 1, 1e-15 );
    }

    TEST( Repair, SplitsEdgesAtVerticesOnThem )
    {
        // The top is in two halves, and the sides know nothing about it.
        for ( const double offset : { 0.0, 1e-3 } )
        {
            test::mesh m = test::box_mesh();
            std::vector<index_t> top;
            for ( std::size_t t = 0; t < m.tris.size() / 3; )
            {
                const auto z = [ & ]( std::size_t k )
                {
                    return m.coords[ 3 * m.tris[ 3 * t + k ] + 2 ];
                };
                if ( z( 0 ) == 1 && z( 1 ) == 1 && z( 2 ) == 1 )
                    remove_triangle( m, t );
                else
                    ++t;
            }
            const std::size_t rest = m.tris.size() / 3;
            const auto at = [ & ]( double x, double y )
            {
                return m.add_vertex( x, y, 1 + offset );
            };
            const index_t a = at( 0, 0 ), b = at( 0.5, 0 ), c = at( 1, 0 ), d = at( 1, 1 ), e = at( 0.5, 1 ),
                          f = at( 0, 1 );
            for ( const auto& [ i, j, k ] :
                  { std::array{ a, b, e }, std::array{ a, e, f }, std::array{ b, c, d }, std::array{ b, d, e } } )
                m.add_triangle( i, j, k );
            repair_options o;
            o.tolerance = 2 * offset;
            const auto r = repair_ok( m.view(), o );
            EXPECT_EQ( r.counts.split_edges, 2u );
            EXPECT_EQ( r.counts.filled_holes, 0u );
            EXPECT_EQ( r.surface.triangles.size() / 3, rest + 4 + 2 );
            EXPECT_NEAR( volume( r.surface.view() ), 1, 2 * offset + 1e-15 );
        }
    }

    TEST( Repair, SplitsAllEdgesOfATriangle )
    {
        // Only one face of the tetrahedron has no vertices in the middle of its edges.
        test::mesh m;
        const index_t a = m.add_vertex( 0, 0, 0 ), b = m.add_vertex( 2, 0, 0 ), c = m.add_vertex( 0, 2, 0 ),
                      top = m.add_vertex( 0, 0, 2 );
        const index_t ab = m.add_vertex( 1, 0, 0 ), bc = m.add_vertex( 1, 1, 0 ), ca = m.add_vertex( 0, 1, 0 );
        m.add_triangle( a, c, b );
        for ( const auto& [ u, middle, w ] :
              { std::array{ a, ab, b }, std::array{ b, bc, c }, std::array{ c, ca, a } } )
        {
            m.add_triangle( u, middle, top );
            m.add_triangle( middle, w, top );
        }
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.split_edges, 3u );
        EXPECT_EQ( r.counts.filled_holes, 0u );
        EXPECT_NEAR( volume( r.surface.view() ), 8.0 / 6, 1e-15 );
    }

    TEST( Repair, OrientsLikeTheLargerPart )
    {
        auto m = test::uv_sphere_mesh( 12, 20 );
        const double expected = volume( m.view() );
        std::mt19937_64 random( 3 );
        std::size_t flipped = 0;
        for ( std::size_t i = 0; i < m.tris.size(); i += 3 )
        {
            if ( random() % 4 != 0 ) continue;
            std::swap( m.tris[ i ], m.tris[ i + 1 ] );
            ++flipped;
        }
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.flipped_triangles, flipped );
        EXPECT_NEAR( volume( r.surface.view() ), expected, 1e-12 );
    }

    TEST( Repair, FillsHoles )
    {
        // One triangle, and a face of a box.
        auto m = test::uv_sphere_mesh( 12, 20 );
        remove_triangle( m, 100 );
        const double expected = volume( test::uv_sphere_mesh( 12, 20 ).view() );
        repair_options o;
        o.hole_surface_id = 7;
        auto r = repair_ok( m.view(), o );
        EXPECT_EQ( r.counts.filled_holes, 1u );
        EXPECT_NEAR( volume( r.surface.view() ), expected, 1e-12 );
        EXPECT_EQ( r.surface.surface_ids.back(), 7 );
        EXPECT_EQ( r.surface.surface_ids.front(), 0 );
        EXPECT_EQ( r.triangle_sources.back(), invalid_index );

        // The rim is not merged, even with a tolerance above the length of its edges.
        o.tolerance = 0.5;
        r = repair_ok( m.view(), o );
        EXPECT_EQ( r.counts.merged_vertices, 0u );
        EXPECT_NEAR( volume( r.surface.view() ), expected, 1e-12 );

        o.fill_holes = false;
        const auto open = repair_surface( m.view(), o );
        ASSERT_TRUE( open );
        EXPECT_EQ( open->remaining.count( issue_kind::open_boundary_edge ), 3u );

        // The rings around a pole, and some triangles elsewhere.
        const auto whole = test::uv_sphere_mesh( 20, 40 );
        auto cap = whole;
        for ( std::size_t t = whole.tris.size() / 3; t-- > 0; )
        {
            double lowest = 1;
            for ( std::size_t k = 0; k < 3; ++k )
                lowest = std::min( lowest, whole.coords[ 3 * whole.tris[ 3 * t + k ] + 2 ] );
            if ( lowest > 0.7 || t % 97 == 5 ) remove_triangle( cap, t );
        }
        r = repair_ok( cap.view() );
        EXPECT_GT( r.counts.filled_holes, 3u );
        EXPECT_EQ( r.counts.open_holes, 0u );
        EXPECT_TRUE( generate( r.surface.view() ) );
    }

    TEST( Repair, FillsAConcaveHoleInAPlane )
    {
        // A star without its top.
        const auto star = test::star_prism_mesh( 7 );
        auto m = star;
        for ( std::size_t t = 0; t < m.tris.size() / 3; )
        {
            double lowest = std::numeric_limits<double>::infinity();
            for ( std::size_t k = 0; k < 3; ++k ) lowest = std::min( lowest, m.coords[ 3 * m.tris[ 3 * t + k ] + 2 ] );
            if ( lowest == 1.0 )
                remove_triangle( m, t );
            else
                ++t;
        }
        ASSERT_LT( m.tris.size(), star.tris.size() );
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.filled_holes, 1u );
        EXPECT_NEAR( volume( r.surface.view() ), volume( star.view() ), 1e-12 );
    }

    TEST( Repair, FillsALargeHole )
    {
        // Both ends of a tube with 1000 vertices each.
        auto m = test::cylinder_mesh( 1000, 1, 1 );
        const double expected = volume( m.view() );
        for ( std::size_t t = m.tris.size() / 3; t-- > 0; )
            if ( std::max( { m.tris[ 3 * t ], m.tris[ 3 * t + 1 ], m.tris[ 3 * t + 2 ] } ) >= 2000 )
                remove_triangle( m, t );
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.filled_holes, 2u );
        EXPECT_NEAR( volume( r.surface.view() ), expected, 1e-12 );
    }

    // Without the triangles with all coordinates k at `value`.
    void remove_side( test::mesh& m, std::size_t k, double value )
    {
        for ( std::size_t t = m.tris.size() / 3; t-- > 0; )
        {
            const auto at = [ & ]( std::size_t i )
            {
                return m.coords[ 3 * m.tris[ 3 * t + i ] + k ];
            };
            if ( at( 0 ) == value && at( 1 ) == value && at( 2 ) == value ) remove_triangle( m, t );
        }
    }

    TEST( Repair, AHoleWithSomethingInIt )
    {
        // Another box stands in the hole; it is open too.
        auto m = test::box_mesh();
        remove_side( m, 2, 1 );
        auto inner = test::box_mesh( 0.4, 0.4, 0.5, 0.2, 0.2, 1 );
        remove_side( inner, 2, 1.5 );
        m.append( inner );
        const auto r = repair_ok( m.view() );
        EXPECT_EQ( r.counts.filled_holes, 2u );
        EXPECT_NEAR( volume( r.surface.view() ), 1 + 0.04 * 0.5, 1e-12 );

        repair_options o;
        o.resolve_intersections = false;
        const auto left = repair_surface( m.view(), o );
        ASSERT_TRUE( left );
        EXPECT_EQ( left->counts.open_holes, 1u );
        EXPECT_EQ( left->remaining.count( issue_kind::open_boundary_edge ), 4u );
        EXPECT_EQ( left->remaining.count( issue_kind::self_intersection ), 0u );
    }

    TEST( Repair, RemovesFlapsAndSmallPieces )
    {
        auto m = test::box_mesh();
        const std::size_t valid = m.tris.size();
        const index_t tip = m.add_vertex( 0.5, -0.5, -0.5 );
        m.add_triangle( 0, 1, tip );
        m.append( test::box_mesh( 3, 0, 0, 0.01, 0.01, 0.01 ) );
        m.append( test::box_mesh( 5, 0, 0, 0.5, 0.5, 0.5 ) );
        repair_options o;
        o.min_piece_size = 0.1;
        const auto r = repair_ok( m.view(), o );
        EXPECT_EQ( r.counts.removed_flaps, 1u );
        EXPECT_EQ( r.counts.removed_pieces, 1u );
        EXPECT_EQ( r.surface.triangles.size(), 2 * valid );
    }

    TEST( Repair, JoinsBodiesWithACommonFace )
    {
        auto m = test::box_mesh();
        m.append( test::box_mesh( 1, 0, 0 ) );
        const auto r = repair_ok( m.view() );
        EXPECT_NEAR( volume( r.surface.view() ), 2, 1e-15 );
        // Kept once as an internal face.
        repair_options o;
        o.plc = true;
        const auto plc = repair_ok( m.view(), o );
        EXPECT_EQ( plc.surface.triangles.size() / 3, 22u );
    }

    TEST( Repair, RemovesAWallBetweenTwoSpaces )
    {
        auto m = test::box_mesh();
        auto other = test::box_mesh( 1, 0, 0 );
        remove_side( other, 0, 1 );
        m.append( other );
        const auto r = repair_ok( m.view() );
        EXPECT_NEAR( volume( r.surface.view() ), 2, 1e-15 );
        EXPECT_EQ( r.surface.triangles.size() / 3, 20u );
        // It is a boundary between regions with plc.
        repair_options o;
        o.plc = true;
        EXPECT_EQ( repair_ok( m.view(), o ).surface.triangles.size(), m.tris.size() );
    }

    TEST( Repair, JoinsBodiesThatOverlap )
    {
        // The second body is inside out.
        auto m = test::box_mesh();
        m.append( test::box_mesh( 0.5, 0.5, 0.5 ), true );
        surface_mesh_view v = m.view();
        std::vector<std::int32_t> ids( 24, 1 );
        std::fill( ids.begin() + 12, ids.end(), 2 );
        v.surface_ids = ids;
        const auto r = repair_ok( v );
        EXPECT_NEAR( volume( r.surface.view() ), 2 - 0.125, 1e-12 );
        EXPECT_GT( r.counts.resolved_intersections, 0u );
        for ( std::size_t t = 0; t < r.triangle_sources.size(); ++t )
        {
            ASSERT_LT( r.triangle_sources[ t ], 24u );
            EXPECT_EQ( r.surface.surface_ids[ t ], ids[ r.triangle_sources[ t ] ] );
        }
        // The seven corners of each box that are not inside the other.
        std::size_t kept = 0;
        for ( std::size_t i = 0; i < r.vertex_sources.size(); ++i )
        {
            if ( r.vertex_sources[ i ] == invalid_index ) continue;
            EXPECT_EQ( geometry::point_at( r.surface.coordinates, i ),
                       geometry::point_at( m.coords, r.vertex_sources[ i ] ) );
            ++kept;
        }
        EXPECT_EQ( kept, 14u );
        EXPECT_LT( kept, r.vertex_sources.size() );
        const auto mesh = generate( r.surface.view() );
        ASSERT_TRUE( mesh );

        repair_options o;
        o.resolve_intersections = false;
        EXPECT_GT( repair_surface( v, o )->remaining.count( issue_kind::self_intersection ), 0u );
        // Both boundaries with plc.
        o = {};
        o.plc = true;
        const auto plc = repair_ok( v, o );
        EXPECT_GT( plc.surface.triangles.size(), r.surface.triangles.size() );
        generate_options options;
        options.plc = true;
        EXPECT_TRUE( generate( plc.surface.view(), options ) );
    }

    TEST( Repair, KeepsOtherBodiesWhenItJoins )
    {
        // Two bodies that overlap, one with a cavity, and one elsewhere.
        auto m = test::box_mesh();
        m.append( test::box_mesh( 10, 0, 0 ) );
        m.append( test::box_mesh( 0.2, 0.2, 0.2, 0.2, 0.2, 0.2 ), true );
        m.append( test::box_mesh( 0.5, 0.5, 0.5 ) );
        const auto r = repair_ok( m.view() );
        EXPECT_NEAR( volume( r.surface.view() ), 1 + 1.875 - 0.008, 1e-12 );
    }

    // Boxes with their sides on a grid: many equal faces, edges and vertices.
    TEST( Repair, JoinsBoxesOnAGrid )
    {
        std::mt19937 random( 1 );
        std::size_t joined = 0;
        for ( int i = 0; i < 1200; ++i )
        {
            const int cells = i % 4 < 2 ? 4 : 8;
            const double scale = i % 2 == 0 ? 1.0 : 1.0 / 3;
            std::vector<char> filled( static_cast<std::size_t>( cells * cells * cells ), 0 );
            std::vector<std::array<int, 6>> boxes;
            test::mesh m;
            for ( int b = 0; b < 2 + i % 5; ++b )
            {
                std::array<int, 6> x{};
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    x[ k ] = static_cast<int>( random() % static_cast<unsigned>( cells ) );
                    x[ k + 3 ] = x[ k ] + 1 + static_cast<int>( random() % static_cast<unsigned>( cells - x[ k ] ) );
                }
                boxes.push_back( x );
                m.append( test::box_mesh( x[ 0 ] * scale, x[ 1 ] * scale, x[ 2 ] * scale, ( x[ 3 ] - x[ 0 ] ) * scale,
                                          ( x[ 4 ] - x[ 1 ] ) * scale, ( x[ 5 ] - x[ 2 ] ) * scale ) );
                for ( int c = 0; c < cells * cells * cells; ++c )
                {
                    const int at[ 3 ] = { c / ( cells * cells ), c / cells % cells, c % cells };
                    bool inside = true;
                    for ( std::size_t k = 0; k < 3; ++k ) inside = inside && at[ k ] >= x[ k ] && at[ k ] < x[ k + 3 ];
                    if ( inside ) filled[ static_cast<std::size_t>( c ) ] = 1;
                }
            }
            // A box inside another without contact is a cavity.
            const auto encloses = [ & ]( const auto& a, const auto& b )
            {
                return a[ 0 ] < b[ 0 ] && a[ 1 ] < b[ 1 ] && a[ 2 ] < b[ 2 ] && b[ 3 ] < a[ 3 ] && b[ 4 ] < a[ 4 ] &&
                       b[ 5 ] < a[ 5 ];
            };
            bool cavity = false;
            for ( const auto& a : boxes )
                for ( const auto& b : boxes ) cavity = cavity || encloses( a, b );
            if ( cavity ) continue;
            const auto r = repair_surface( m.view() );
            ASSERT_TRUE( r );
            const double expected =
                static_cast<double>( std::count( filled.begin(), filled.end(), 1 ) ) * scale * scale * scale;
            EXPECT_NEAR( volume( r->surface.view() ), expected, 1e-10 ) << i;
            // The result can meet itself at edges and vertices.
            for ( const auto& issue : r->remaining.issues )
                EXPECT_TRUE( issue.kind == issue_kind::non_manifold_edge ||
                             issue.kind == issue_kind::non_manifold_vertex )
                    << i << ' ' << to_string( issue.kind );
            if ( r->counts.resolved_intersections > 0 ) ++joined;
        }
        EXPECT_GT( joined, 800u );
    }

    TEST( Repair, JoinsBodiesInAnyDirection )
    {
        const std::vector<test::mesh> shapes{ test::box_mesh( -0.5, -0.5, -0.5 ), test::uv_sphere_mesh( 9, 14, 0.7 ),
                                              test::star_prism_mesh( 5, 0.9, 0.4, 0.5 ),
                                              test::cylinder_mesh( 16, 0.5, 1.2 ) };
        std::mt19937 random( 5 );
        const auto between = [ & ]( double a, double b )
        {
            return a + ( b - a ) * static_cast<double>( random() ) * 0x1p-32;
        };
        for ( int i = 0; i < 150; ++i )
        {
            test::mesh m;
            double largest = 0, sum = 0;
            for ( int b = 0; b < 2 + i % 3; ++b )
            {
                auto body = shapes[ random() % shapes.size() ];
                const double turn = between( 0, 6.3 ), tilt = between( 0, 3.2 );
                const geometry::point3d shift{ between( -0.5, 0.5 ), between( -0.5, 0.5 ), between( -0.5, 0.5 ) };
                for ( std::size_t v = 0; v < body.coords.size(); v += 3 )
                {
                    const double x = body.coords[ v ], y = body.coords[ v + 1 ], z = body.coords[ v + 2 ];
                    const double u = x * std::cos( turn ) - y * std::sin( turn );
                    const double w = x * std::sin( turn ) + y * std::cos( turn );
                    body.coords[ v ] = u + shift[ 0 ];
                    body.coords[ v + 1 ] = w * std::cos( tilt ) - z * std::sin( tilt ) + shift[ 1 ];
                    body.coords[ v + 2 ] = w * std::sin( tilt ) + z * std::cos( tilt ) + shift[ 2 ];
                }
                const double size = std::fabs( volume( body.view() ) );
                largest = std::max( largest, size );
                sum += size;
                m.append( body, volume( body.view() ) < 0 );
            }
            const auto r = repair_ok( m.view() );
            EXPECT_GT( volume( r.surface.view() ), 0.999 * largest ) << i;
            EXPECT_LT( volume( r.surface.view() ), 1.001 * sum ) << i;
        }
    }

    // Boxes whose faces are in one plane only up to rounding: many lines through almost the same
    // point.
    TEST( Repair, SplitsTiltedBoxesThatTouch )
    {
        std::mt19937 random( 3 );
        for ( int i = 0; i < 300; ++i )
        {
            const double turn = 0.01 * static_cast<double>( random() % 600 );
            test::mesh m;
            for ( int b = 0; b < 2 + i % 5; ++b )
            {
                std::array<double, 6> x{};
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    x[ k ] = static_cast<double>( random() % 5 ) / 3;
                    x[ k + 3 ] = static_cast<double>( 1 + random() % 3 ) / 3;
                }
                m.append( test::box_mesh( x[ 0 ], x[ 1 ], x[ 2 ], x[ 3 ], x[ 4 ], x[ 5 ] ) );
            }
            for ( std::size_t v = 0; v < m.coords.size(); v += 3 )
            {
                const double x = m.coords[ v ], y = m.coords[ v + 1 ];
                m.coords[ v ] = x * std::cos( turn ) - y * std::sin( turn );
                m.coords[ v + 1 ] = x * std::sin( turn ) + y * std::cos( turn );
            }
            repair_options options;
            options.plc = true;
            EXPECT_TRUE( repair_surface( m.view(), options ) ) << i;
        }
    }

    TEST( Repair, UnfoldsANoisySurface )
    {
        auto m = test::uv_sphere_mesh( 40, 60 );
        const double expected = volume( m.view() );
        std::mt19937_64 random( 3 );
        std::uniform_real_distribution<double> noise( -0.02, 0.02 );
        for ( double& x : m.coords ) x += noise( random );
        const auto r = repair_surface( m.view() );
        ASSERT_TRUE( r );
        EXPECT_GT( r->counts.resolved_intersections, 100u );
        EXPECT_EQ( r->remaining.count( issue_kind::self_intersection ), 0u );
        EXPECT_EQ( r->remaining.count( issue_kind::open_boundary_edge ), 0u );
        EXPECT_NEAR( volume( r->surface.view() ), expected, 0.01 );
        // Parts can meet at a vertex.
        generate_options o;
        o.plc = true;
        const auto mesh = generate( r->surface.view(), o );
        ASSERT_TRUE( mesh ) << mesh.error().message;
    }

    TEST( Repair, SplitsSegmentsWithTheirEdges )
    {
        auto m = test::box_mesh();
        m.append( test::box_mesh( 0.3, -0.5, 0.5, 0.4, 1, 1 ) );
        index_t a = invalid_index, b = invalid_index; // the upper edge in front
        for ( index_t v = 0; v < 8; ++v )
        {
            const auto p = geometry::point_at( m.coords, v );
            if ( p[ 1 ] == 0 && p[ 2 ] == 1 ) ( p[ 0 ] == 0 ? a : b ) = v;
        }
        m.add_segment( a, b );
        repair_options o;
        o.plc = true;
        const auto r = repair_ok( m.view(), o );
        EXPECT_EQ( r.surface.segments.size() / 2, 3u );
    }

    TEST( Repair, KeepsOpenSurfacesWithPlc )
    {
        test::mesh m;
        m.add_vertex( 0, 0, 0 );
        m.add_vertex( 1, 0, 0 );
        m.add_vertex( 0, 1, 0 );
        m.add_vertex( 1, 1, 0 );
        m.add_vertex( 1, 0, 0 );
        m.add_triangle( 0, 1, 2 );
        m.add_triangle( 3, 4, 2 );
        m.add_segment( 1, 4 );
        m.add_segment( 0, 4 );
        repair_options o;
        o.plc = true;
        const auto r = repair_ok( m.view(), o );
        EXPECT_EQ( r.surface.triangles, ( std::vector<index_t>{ 0, 1, 2, 3, 1, 2 } ) );
        EXPECT_EQ( r.surface.segments, ( std::vector<index_t>{ 0, 1 } ) );
        EXPECT_EQ( r.counts.filled_holes + r.counts.flipped_triangles, 0u );
    }

    TEST( Repair, RandomDamage )
    {
        const std::vector<test::mesh> shapes{ test::uv_sphere_mesh( 12, 20 ), test::cylinder_mesh( 24, 1, 2 ),
                                              test::star_prism_mesh( 5 ), test::hollow_box_mesh() };
        std::mt19937_64 random( 11 );
        for ( unsigned i = 0; i < 80; ++i )
        {
            auto m = torn( shapes[ i % shapes.size() ], 1e-4, i );
            for ( int k = 0; k < 3; ++k ) remove_triangle( m, random() % ( m.tris.size() / 3 ) );
            for ( std::size_t t = 0; t < m.tris.size() / 3; ++t )
                if ( random() % 5 == 0 ) std::swap( m.tris[ 3 * t ], m.tris[ 3 * t + 1 ] );
            const std::size_t copy = 3 * ( random() % ( m.tris.size() / 3 ) );
            m.add_triangle( m.tris[ copy ], m.tris[ copy + 1 ], m.tris[ copy + 2 ] );
            repair_options o;
            o.tolerance = 1e-3;
            const auto r = repair_ok( m.view(), o );
            const double expected = std::fabs( volume( shapes[ i % shapes.size() ].view() ) );
            EXPECT_NEAR( std::fabs( volume( r.surface.view() ) ), expected, 0.06 * expected ) << i;
        }
    }

    TEST( Repair, Errors )
    {
        const auto m = test::box_mesh();
        for ( const double x : { -1.0, std::numeric_limits<double>::infinity() } )
        {
            repair_options o;
            o.tolerance = x;
            EXPECT_FALSE( repair_surface( m.view(), o ) );
            o = {};
            o.min_piece_size = x;
            EXPECT_FALSE( repair_surface( m.view(), o ) );
        }
        auto bad = m;
        bad.tris[ 0 ] = 99;
        const auto r = repair_surface( bad.view() );
        ASSERT_FALSE( r );
        EXPECT_EQ( r.error().code, error_code::invalid_input );
        bad.tris = { 0, 1 };
        EXPECT_FALSE( repair_surface( bad.view() ) );
        EXPECT_FALSE( repair_ok( test::box_mesh().view() ).surface.triangles.empty() );
        const auto empty = repair_surface( {} );
        ASSERT_TRUE( empty );
        EXPECT_FALSE( empty->remaining.is_valid() );
    }

    TEST( Repair, DoesNotDependOnTheThreads )
    {
        test::mesh m = test::uv_sphere_mesh( 30, 60, 1 );
        test::mesh other = test::uv_sphere_mesh( 30, 60, 1 );
        for ( std::size_t i = 0; i < other.coords.size(); i += 3 ) other.coords[ i ] += 0.7;
        m.append( other );
        repair_options options;
        options.threads = 1;
        const auto one = repair_surface( m.view(), options );
        options.threads = 4;
        const auto four = repair_surface( m.view(), options );
        ASSERT_TRUE( one );
        ASSERT_TRUE( four );
        EXPECT_GT( one->counts.resolved_intersections, 0u );
        EXPECT_TRUE( one->remaining.is_valid() );
        EXPECT_EQ( one->surface.coordinates, four->surface.coordinates );
        EXPECT_EQ( one->surface.triangles, four->surface.triangles );
    }
} // namespace tetramesh
