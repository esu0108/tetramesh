#include "meshes.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <map>
#include <set>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using point = std::array<double, 3>;

        // Equal vertices are joined and repeated triangles dropped.
        test::mesh merged( std::initializer_list<const test::mesh*> parts )
        {
            test::mesh out;
            std::map<point, index_t> ids;
            std::set<std::array<index_t, 3>> seen;
            for ( const test::mesh* m : parts )
            {
                std::vector<index_t> map( m->vertex_count() );
                for ( index_t v = 0; v < m->vertex_count(); ++v )
                {
                    const point p{ m->coords[ 3 * v ], m->coords[ 3 * v + 1 ], m->coords[ 3 * v + 2 ] };
                    const auto it = ids.find( p );
                    map[ v ] = it != ids.end()
                                   ? it->second
                                   : ids.emplace( p, out.add_vertex( p[ 0 ], p[ 1 ], p[ 2 ] ) ).first->second;
                }
                for ( std::size_t t = 0; t < m->tris.size(); t += 3 )
                {
                    std::array<index_t, 3> f{ map[ m->tris[ t ] ], map[ m->tris[ t + 1 ] ], map[ m->tris[ t + 2 ] ] };
                    std::array<index_t, 3> key = f;
                    std::sort( key.begin(), key.end() );
                    if ( seen.insert( key ).second ) out.add_triangle( f[ 0 ], f[ 1 ], f[ 2 ] );
                }
            }
            return out;
        }

        point vertex( const tet_mesh& m, index_t v )
        {
            return { m.coordinates[ 3 * v ], m.coordinates[ 3 * v + 1 ], m.coordinates[ 3 * v + 2 ] };
        }

        double volume( const tet_mesh& m, std::int32_t region, bool all = true )
        {
            double s = 0;
            for ( std::size_t t = 0; t < m.tetrahedra.size() / 4; ++t )
            {
                if ( !all && m.tetrahedron_regions[ t ] != region ) continue;
                const point a = vertex( m, m.tetrahedra[ 4 * t ] ), b = vertex( m, m.tetrahedra[ 4 * t + 1 ] ),
                            c = vertex( m, m.tetrahedra[ 4 * t + 2 ] ), d = vertex( m, m.tetrahedra[ 4 * t + 3 ] );
                const double u[ 3 ] = { b[ 0 ] - a[ 0 ], b[ 1 ] - a[ 1 ], b[ 2 ] - a[ 2 ] };
                const double v[ 3 ] = { c[ 0 ] - a[ 0 ], c[ 1 ] - a[ 1 ], c[ 2 ] - a[ 2 ] };
                const double w[ 3 ] = { d[ 0 ] - a[ 0 ], d[ 1 ] - a[ 1 ], d[ 2 ] - a[ 2 ] };
                s += ( u[ 0 ] * ( v[ 1 ] * w[ 2 ] - v[ 2 ] * w[ 1 ] ) - u[ 1 ] * ( v[ 0 ] * w[ 2 ] - v[ 2 ] * w[ 0 ] ) +
                       u[ 2 ] * ( v[ 0 ] * w[ 1 ] - v[ 1 ] * w[ 0 ] ) ) /
                     6.0;
            }
            return s;
        }

        // Of the triangles whose normal has a positive [ 0 ] or negative [ 1 ] product
        // with `normal`.
        std::array<double, 2> sided_area( const tet_mesh& m, const std::set<index_t>& sources, const point& normal )
        {
            std::array<double, 2> area{ 0, 0 };
            for ( std::size_t b = 0; b < m.boundary_triangle_sources.size(); ++b )
            {
                if ( !sources.count( m.boundary_triangle_sources[ b ] ) ) continue;
                const point p = vertex( m, m.boundary_triangles[ 3 * b ] ),
                            q = vertex( m, m.boundary_triangles[ 3 * b + 1 ] ),
                            r = vertex( m, m.boundary_triangles[ 3 * b + 2 ] );
                const double u[ 3 ] = { q[ 0 ] - p[ 0 ], q[ 1 ] - p[ 1 ], q[ 2 ] - p[ 2 ] };
                const double v[ 3 ] = { r[ 0 ] - p[ 0 ], r[ 1 ] - p[ 1 ], r[ 2 ] - p[ 2 ] };
                const double n[ 3 ] = { u[ 1 ] * v[ 2 ] - u[ 2 ] * v[ 1 ], u[ 2 ] * v[ 0 ] - u[ 0 ] * v[ 2 ],
                                        u[ 0 ] * v[ 1 ] - u[ 1 ] * v[ 0 ] };
                const double d = n[ 0 ] * normal[ 0 ] + n[ 1 ] * normal[ 1 ] + n[ 2 ] * normal[ 2 ];
                area[ d > 0 ? 0 : 1 ] += 0.5 * std::sqrt( n[ 0 ] * n[ 0 ] + n[ 1 ] * n[ 1 ] + n[ 2 ] * n[ 2 ] );
            }
            return area;
        }

        std::set<index_t> on_plane( const test::mesh& m, int axis, double value )
        {
            std::set<index_t> out;
            for ( std::size_t t = 0; t < m.tris.size() / 3; ++t )
            {
                bool all = true;
                for ( std::size_t k = 0; k < 3; ++k )
                    all = all && m.coords[ 3 * m.tris[ 3 * t + k ] + static_cast<std::size_t>( axis ) ] == value;
                if ( all ) out.insert( static_cast<index_t>( t ) );
            }
            return out;
        }

        generate_options plc( bool refine = false )
        {
            generate_options o;
            o.plc = true;
            o.threads = 2;
            o.merge_coplanar_facets = false;
            if ( refine )
            {
                o.refinement.enabled = true;
                o.refinement.size.global_size = 0.25;
                o.optimization.enabled = true;
            }
            return o;
        }

        // They share the face x = 1.
        test::mesh two_boxes()
        {
            const test::mesh a = test::box_mesh( 0, 0, 0 ), b = test::box_mesh( 1, 0, 0 );
            return merged( { &a, &b } );
        }

        // A square inside the box.
        test::mesh box_with_sheet()
        {
            test::mesh m = test::box_mesh();
            const index_t p = m.add_vertex( 0.25, 0.25, 0.5 ), q = m.add_vertex( 0.75, 0.25, 0.5 ),
                          r = m.add_vertex( 0.75, 0.75, 0.5 ), s = m.add_vertex( 0.25, 0.75, 0.5 );
            m.add_triangle( p, q, r );
            m.add_triangle( p, r, s );
            return m;
        }

        // A triangle on a bottom edge, which then has three.
        test::mesh box_with_fin()
        {
            test::mesh m = test::box_mesh();
            const index_t c = m.add_vertex( 0.5, 0.6, 0.7 );
            m.add_triangle( 0, 1, c );
            return m;
        }

        TEST( Plc, ValidationAcceptsOnlyWithTheOption )
        {
            for ( const test::mesh& m : { two_boxes(), box_with_sheet(), box_with_fin() } )
            {
                const auto strict = validate_surface( m.view() );
                ASSERT_TRUE( strict );
                EXPECT_FALSE( strict.value().is_valid() );
                validation_options vo;
                vo.plc = true;
                const auto loose = validate_surface( m.view(), vo );
                ASSERT_TRUE( loose );
                EXPECT_TRUE( loose.value().is_valid() );
                const auto g = generate( m.view() );
                ASSERT_FALSE( g );
                EXPECT_EQ( g.error().code, error_code::invalid_input );
            }
            // A sheet through the side of the box.
            test::mesh m = test::box_mesh();
            const index_t p = m.add_vertex( 0.5, 0.5, 0.5 ), q = m.add_vertex( 1.5, 0.5, 0.5 ),
                          r = m.add_vertex( 1.5, 0.6, 0.6 );
            m.add_triangle( p, q, r );
            validation_options vo;
            vo.plc = true;
            const auto rep = validate_surface( m.view(), vo );
            ASSERT_TRUE( rep );
            EXPECT_GT( rep.value().count( issue_kind::self_intersection ), 0u );
        }

        TEST( Plc, TwoBoxesSharingAFace )
        {
            const test::mesh m = two_boxes();
            const std::set<index_t> shared = on_plane( m, 0, 1.0 );
            ASSERT_EQ( shared.size(), 2u );
            for ( const bool refine : { false, true } )
            {
                const auto g = generate( m.view(), plc( refine ) );
                ASSERT_TRUE( g ) << g.error().message;
                EXPECT_NEAR( volume( g.value().mesh, 0 ), 2.0, 1e-12 );
                EXPECT_EQ( g.value().statistics.hole_spaces, 0u );
                // From both sides.
                const auto a = sided_area( g.value().mesh, shared, { 1, 0, 0 } );
                EXPECT_NEAR( a[ 0 ], 1.0, 1e-12 );
                EXPECT_NEAR( a[ 1 ], 1.0, 1e-12 );
                EXPECT_TRUE( validate_mesh( g.value().mesh, m.view() ).is_valid() );
            }
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 }, { { 1.5, 0.5, 0.5 }, 2 } };
            generate_options o = plc( true );
            o.region_seeds = seeds;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            EXPECT_NEAR( volume( g.value().mesh, 1, false ), 1.0, 1e-12 );
            EXPECT_NEAR( volume( g.value().mesh, 2, false ), 1.0, 1e-12 );
            EXPECT_EQ( g.value().statistics.regions, 2u );
        }

        TEST( Plc, FacetInsideTheVolume )
        {
            const test::mesh m = box_with_sheet();
            const std::set<index_t> sheet = on_plane( m, 2, 0.5 );
            ASSERT_EQ( sheet.size(), 2u );
            for ( const bool refine : { false, true } )
            {
                const auto g = generate( m.view(), plc( refine ) );
                ASSERT_TRUE( g ) << g.error().message;
                EXPECT_NEAR( volume( g.value().mesh, 0 ), 1.0, 1e-12 );
                const auto a = sided_area( g.value().mesh, sheet, { 0, 0, 1 } );
                EXPECT_NEAR( a[ 0 ], 0.25, 1e-12 );
                EXPECT_NEAR( a[ 1 ], 0.25, 1e-12 );
                // No tetrahedron crosses the sheet.
                const tet_mesh& out = g.value().mesh;
                for ( std::size_t t = 0; t < out.tetrahedra.size() / 4; ++t )
                {
                    bool below = false, above = false, inside = true;
                    for ( std::size_t k = 0; k < 4; ++k )
                    {
                        const point p = vertex( out, out.tetrahedra[ 4 * t + k ] );
                        below = below || p[ 2 ] < 0.5;
                        above = above || p[ 2 ] > 0.5;
                        inside = inside && p[ 0 ] > 0.25 && p[ 0 ] < 0.75 && p[ 1 ] > 0.25 && p[ 1 ] < 0.75;
                    }
                    EXPECT_FALSE( below && above && inside ) << "tetrahedron " << t;
                }
                if ( refine )
                {
                    adapt_options ao;
                    ao.refinement.size.global_size = 0.15;
                    ao.threads = 2;
                    const auto r = refine_mesh( out, m.view(), ao );
                    ASSERT_TRUE( r ) << r.error().message;
                    const auto ra = sided_area( r.value().mesh, sheet, { 0, 0, 1 } );
                    EXPECT_NEAR( ra[ 0 ], 0.25, 1e-12 );
                    EXPECT_NEAR( ra[ 1 ], 0.25, 1e-12 );
                    coarsen_options co;
                    co.size.global_size = 0.5;
                    co.threads = 2;
                    const auto c = coarsen_mesh( r.value().mesh, m.view(), co );
                    ASSERT_TRUE( c ) << c.error().message;
                    const auto ca = sided_area( c.value().mesh, sheet, { 0, 0, 1 } );
                    EXPECT_NEAR( ca[ 0 ], 0.25, 1e-12 );
                    EXPECT_NEAR( ca[ 1 ], 0.25, 1e-12 );
                    EXPECT_LT( c.value().mesh.tetrahedra.size(), r.value().mesh.tetrahedra.size() );
                }
            }
        }

        TEST( Plc, ThreadCountAndSeveralMaterials )
        {
            // Edges of four triangles.
            const test::mesh a = test::box_mesh( 0, 0, 0 ), b = test::box_mesh( 1, 0, 0 ),
                             c = test::box_mesh( 0, 1, 0 ), d = test::box_mesh( 1, 1, 0 );
            const test::mesh m = merged( { &a, &b, &c, &d } );
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 },
                                          { { 1.5, 0.5, 0.5 }, 2 },
                                          { { 0.5, 1.5, 0.5 }, 3 },
                                          { { 1.5, 1.5, 0.5 }, 4 } };
            generate_options o = plc( true );
            o.region_seeds = seeds;
            o.threads = 1;
            const auto one = generate( m.view(), o );
            o.threads = 3;
            const auto three = generate( m.view(), o );
            ASSERT_TRUE( one ) << one.error().message;
            ASSERT_TRUE( three ) << three.error().message;
            EXPECT_EQ( one.value().mesh.coordinates, three.value().mesh.coordinates );
            EXPECT_EQ( one.value().mesh.tetrahedra, three.value().mesh.tetrahedra );
            EXPECT_EQ( one.value().mesh.boundary_triangles, three.value().mesh.boundary_triangles );
            for ( std::int32_t r = 1; r <= 4; ++r ) EXPECT_NEAR( volume( one.value().mesh, r, false ), 1.0, 1e-12 );
        }

        TEST( Plc, FinOnAnEdgeOfThreeTriangles )
        {
            const test::mesh m = box_with_fin();
            const std::set<index_t> fin{ 12 };
            for ( const bool refine : { false, true } )
            {
                const auto g = generate( m.view(), plc( refine ) );
                ASSERT_TRUE( g ) << g.error().message;
                EXPECT_NEAR( volume( g.value().mesh, 0 ), 1.0, 1e-12 );
                // The normal of the fin.
                const auto a = sided_area( g.value().mesh, fin, { 0, -0.7, 0.6 } );
                const double area = 0.5 * std::sqrt( 0.7 * 0.7 + 0.6 * 0.6 );
                EXPECT_NEAR( a[ 0 ], area, 1e-12 );
                EXPECT_NEAR( a[ 1 ], area, 1e-12 );
            }
            // A wedge of about 6 degrees.
            test::mesh thin = test::box_mesh();
            const index_t c = thin.add_vertex( 0.5, 0.9, 0.1 );
            thin.add_triangle( 0, 1, c );
            const auto g = generate( thin.view(), plc( true ) );
            ASSERT_TRUE( g ) << g.error().message;
            bool protected_edge = false;
            for ( std::size_t s = 0; 2 * s + 1 < g.value().mesh.diagnostics.protected_segments.size(); ++s )
            {
                const index_t u = g.value().mesh.diagnostics.protected_segments[ 2 * s ],
                              v = g.value().mesh.diagnostics.protected_segments[ 2 * s + 1 ];
                protected_edge = protected_edge || ( std::min( u, v ) == 0 && std::max( u, v ) == 1 );
            }
            EXPECT_TRUE( protected_edge );
            EXPECT_FALSE( g.value().statistics.refinement.budget_exhausted );
        }

        TEST( Plc, MergedCoplanarFacetsStopAtInternalBoundaries )
        {
            const test::mesh m = two_boxes();
            generate_options o = plc( true );
            o.merge_coplanar_facets = true;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            EXPECT_NEAR( volume( g.value().mesh, 0 ), 2.0, 1e-12 );
            // The coplanar sides of the two boxes are separate groups.
            const auto& groups = g.value().mesh.input_triangle_groups;
            std::set<index_t> y0;
            for ( const index_t t : on_plane( m, 1, 0.0 ) ) y0.insert( groups[ t ] );
            EXPECT_EQ( y0.size(), 2u );
        }

        TEST( Plc, FinOnAnEdgeInsideAMergedFacet )
        {
            // A flat sheet with a fin on its inner edge ao: that edge must stay, though
            // the sheet is one coplanar group and would be flipped without the fin.
            for ( const bool fin_first : { true, false } )
                for ( const bool refine : { false, true } )
                {
                    test::mesh m = test::box_mesh();
                    const index_t a = m.add_vertex( 0.1, 0.5, 0.5 ), b = m.add_vertex( 0.35, 0.45, 0.5 ),
                                  c = m.add_vertex( 0.9, 0.5, 0.5 ), d = m.add_vertex( 0.35, 0.55, 0.5 ),
                                  o = m.add_vertex( 0.6, 0.5, 0.5 ), top = m.add_vertex( 0.3, 0.4, 0.8 );
                    if ( fin_first ) m.add_triangle( a, o, top );
                    m.add_triangle( a, b, o );
                    m.add_triangle( b, c, o );
                    m.add_triangle( c, d, o );
                    m.add_triangle( d, a, o );
                    if ( !fin_first ) m.add_triangle( a, o, top );
                    const std::size_t sheet = fin_first ? 13 : 12;
                    generate_options opt = plc( refine );
                    opt.merge_coplanar_facets = true;
                    const auto g = generate( m.view(), opt );
                    ASSERT_TRUE( g ) << g.error().message;
                    EXPECT_NEAR( volume( g.value().mesh, 0 ), 1.0, 1e-12 );
                    const auto& groups = g.value().mesh.input_triangle_groups;
                    EXPECT_EQ( groups[ sheet ], groups[ sheet + 2 ] );
                    const auto& tri = g.value().mesh.surface_triangles;
                    bool kept = false;
                    for ( std::size_t t = sheet; t < sheet + 4; ++t )
                        for ( std::size_t k = 0; k < 3; ++k )
                        {
                            const index_t u = tri[ 3 * t + k ], v = tri[ 3 * t + ( k + 1 ) % 3 ];
                            kept = kept || ( std::min( u, v ) == a && std::max( u, v ) == o );
                        }
                    EXPECT_TRUE( kept );
                }
        }

        TEST( Plc, FacetOutsideEverything )
        {
            test::mesh m = test::box_mesh();
            const index_t p = m.add_vertex( 2, 0, 0 ), q = m.add_vertex( 3, 0, 0 ), r = m.add_vertex( 2, 1, 0 );
            m.add_triangle( p, q, r );
            const auto g = generate( m.view(), plc() );
            ASSERT_FALSE( g );
            EXPECT_EQ( g.error().code, error_code::invalid_input );
            EXPECT_EQ( g.error().stage, failure_stage::region_classification );
            ASSERT_FALSE( g.error().elements.empty() );
            EXPECT_EQ( g.error().elements[ 0 ], 12u );
            // Only the box is meshed.
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 3 } };
            generate_options o = plc();
            o.region_seeds = seeds;
            const auto s = generate( m.view(), o );
            ASSERT_TRUE( s ) << s.error().message;
            EXPECT_NEAR( volume( s.value().mesh, 3, false ), 1.0, 1e-12 );
        }

        TEST( Plc, FacetsOutsideTheMeshedVolumeAreNotRefined )
        {
            test::mesh m = test::box_mesh();
            const auto add_square = [ & ]( double z, double tilt )
            {
                const index_t a = m.add_vertex( 1.05, 0, z ), b = m.add_vertex( 3.05, 0, z ),
                              c = m.add_vertex( 3.05, 1, z + tilt ), d = m.add_vertex( 1.05, 1, z );
                m.add_triangle( a, b, c );
                m.add_triangle( a, c, d );
            };
            add_square( 0.4, 0.01 );
            add_square( 0.7, 0.02 );
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 } };
            const auto vertices_outside = [ & ]( bool refine )
            {
                generate_options o = plc();
                o.region_seeds = seeds;
                o.refinement.enabled = refine;
                o.refinement.size.global_size = 0.2;
                const auto g = generate( m.view(), o );
                EXPECT_TRUE( g );
                std::size_t n = 0;
                if ( g )
                    for ( std::size_t i = 0; i < g.value().mesh.coordinates.size(); i += 3 )
                        if ( g.value().mesh.coordinates[ i ] > 1.01 ) ++n;
                return n;
            };
            EXPECT_EQ( vertices_outside( true ), vertices_outside( false ) );
        }

        TEST( Plc, IsolatedPointsAreVertices )
        {
            // A vertex of no triangle is kept, also by refinement and coarsening.
            test::mesh m = test::box_mesh();
            m.add_vertex( 0.3, 0.4, 0.5 );
            const auto uses = []( const tet_mesh& t )
            {
                return std::find( t.tetrahedra.begin(), t.tetrahedra.end(), index_t{ 8 } ) != t.tetrahedra.end();
            };
            const auto g = generate( m.view(), plc( true ) );
            ASSERT_TRUE( g ) << g.error().message;
            EXPECT_TRUE( uses( g.value().mesh ) );
            coarsen_options co;
            co.size.global_size = 1.0;
            co.threads = 2;
            const auto c = coarsen_mesh( g.value().mesh, m.view(), co );
            ASSERT_TRUE( c ) << c.error().message;
            EXPECT_TRUE( uses( c.value().mesh ) );
        }

        TEST( Plc, ValidationNeedsBothSidesOfAnInnerFace )
        {
            const test::mesh m = box_with_sheet();
            const auto g = generate( m.view(), plc() );
            ASSERT_TRUE( g ) << g.error().message;
            ASSERT_TRUE( validate_mesh( g.value().mesh, m.view() ).is_valid() );
            tet_mesh bad = g.value().mesh;
            std::size_t b = 0;
            while ( bad.boundary_triangle_sources[ b ] < 12 ) ++b;
            bad.boundary_triangles.erase( bad.boundary_triangles.begin() + static_cast<std::ptrdiff_t>( 3 * b ),
                                          bad.boundary_triangles.begin() + static_cast<std::ptrdiff_t>( 3 * b + 3 ) );
            bad.boundary_triangle_sources.erase( bad.boundary_triangle_sources.begin() +
                                                 static_cast<std::ptrdiff_t>( b ) );
            bad.boundary_triangle_tetrahedra.erase( bad.boundary_triangle_tetrahedra.begin() +
                                                    static_cast<std::ptrdiff_t>( b ) );
            bad.boundary_triangle_surface_ids.erase( bad.boundary_triangle_surface_ids.begin() +
                                                     static_cast<std::ptrdiff_t>( b ) );
            const auto rep = validate_mesh( bad, m.view() );
            EXPECT_FALSE( rep.is_valid() );
        }

        double length( const point& a, const point& b )
        {
            return std::sqrt( ( a[ 0 ] - b[ 0 ] ) * ( a[ 0 ] - b[ 0 ] ) + ( a[ 1 ] - b[ 1 ] ) * ( a[ 1 ] - b[ 1 ] ) +
                              ( a[ 2 ] - b[ 2 ] ) * ( a[ 2 ] - b[ 2 ] ) );
        }

        // Their lengths add up to that of the segment.
        void expect_segment_kept( const tet_mesh& m, const test::mesh& in, index_t s )
        {
            double sum = 0;
            std::size_t edges = 0;
            for ( std::size_t e = 0; e < m.segment_edge_sources.size(); ++e )
            {
                if ( m.segment_edge_sources[ e ] != s ) continue;
                sum += length( vertex( m, m.segment_edges[ 2 * e ] ), vertex( m, m.segment_edges[ 2 * e + 1 ] ) );
                ++edges;
            }
            const index_t a = in.segs[ 2 * s ], b = in.segs[ 2 * s + 1 ];
            const point pa{ in.coords[ 3 * a ], in.coords[ 3 * a + 1 ], in.coords[ 3 * a + 2 ] };
            const point pb{ in.coords[ 3 * b ], in.coords[ 3 * b + 1 ], in.coords[ 3 * b + 2 ] };
            EXPECT_GT( edges, 0u ) << "segment " << s;
            EXPECT_NEAR( sum, length( pa, pb ), 1e-12 ) << "segment " << s;
        }

        TEST( PlcSegments, Validation )
        {
            const auto issues = []( const test::mesh& m )
            {
                const auto r = validate_surface( m.view() );
                EXPECT_TRUE( r );
                std::vector<issue_kind> out;
                for ( const auto& i : r.value().issues )
                    if ( i.severity == issue_severity::error ) out.push_back( i.kind );
                return out;
            };
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 0.2, 0.3, 0.4 ), b = m.add_vertex( 0.8, 0.6, 0.7 ),
                          c = m.add_vertex( 0.5, 0.9, 0.5 );
            {
                test::mesh ok = m;
                ok.add_segment( a, b );
                ok.add_segment( b, c ); // a polyline
                ok.add_segment( 0, 1 ); // an edge of the box
                ok.add_segment( 0, b ); // from a corner of the box
                EXPECT_TRUE( issues( ok ).empty() );
                const auto r = validate_surface( ok.view() );
                EXPECT_EQ( r.value().count( issue_kind::unreferenced_vertex ), 0u );
            }
            {
                test::mesh bad = m;
                bad.add_segment( a, a );
                bad.add_segment( a, 99 );
                EXPECT_EQ( issues( bad ),
                           ( std::vector<issue_kind>{ issue_kind::invalid_segment, issue_kind::invalid_segment } ) );
            }
            {
                test::mesh bad = m;
                bad.add_segment( a, b );
                bad.add_segment( b, a );
                EXPECT_EQ( issues( bad ), std::vector<issue_kind>{ issue_kind::duplicate_segment } );
            }
            {
                test::mesh bad = m; // through the side x = 1
                const index_t out = bad.add_vertex( 1.5, 0.5, 0.5 );
                bad.add_segment( a, out );
                const auto k = issues( bad );
                EXPECT_FALSE( k.empty() );
                for ( const auto kind : k ) EXPECT_EQ( kind, issue_kind::segment_intersection );
            }
            {
                test::mesh bad = m; // two segments crossing
                const index_t p = bad.add_vertex( 0.2, 0.5, 0.5 ), q = bad.add_vertex( 0.8, 0.5, 0.5 ),
                              r = bad.add_vertex( 0.5, 0.2, 0.5 ), s = bad.add_vertex( 0.5, 0.8, 0.5 );
                bad.add_segment( p, q );
                bad.add_segment( r, s );
                EXPECT_EQ( issues( bad ), std::vector<issue_kind>{ issue_kind::segments_intersect } );
            }
            {
                test::mesh bad = m; // overlapping from a shared end
                const index_t p = bad.add_vertex( 0.2, 0.5, 0.5 ), q = bad.add_vertex( 0.8, 0.5, 0.5 ),
                              r = bad.add_vertex( 0.5, 0.5, 0.5 );
                bad.add_segment( p, q );
                bad.add_segment( p, r );
                const auto k = issues( bad );
                EXPECT_NE( std::find( k.begin(), k.end(), issue_kind::segments_intersect ), k.end() );
                // The same direction, but not collinear.
                test::mesh ok = m;
                const index_t p2 = ok.add_vertex( 0.2, 0.5, 0.5 ), q2 = ok.add_vertex( 0.8, 0.5, 0.5 ),
                              r2 = ok.add_vertex( 0.5, 0.5, 0.6 );
                ok.add_segment( p2, q2 );
                ok.add_segment( p2, r2 );
                EXPECT_TRUE( issues( ok ).empty() );
            }
            {
                test::mesh bad = m; // a vertex inside a segment, one on a face
                const index_t p = bad.add_vertex( 0.2, 0.5, 0.5 ), q = bad.add_vertex( 0.8, 0.5, 0.5 );
                bad.add_vertex( 0.5, 0.5, 0.5 );
                bad.add_vertex( 0.5, 0.5, 1.0 );
                bad.add_segment( p, q );
                const auto k = issues( bad );
                EXPECT_NE( std::find( k.begin(), k.end(), issue_kind::vertex_on_segment ), k.end() );
                EXPECT_NE( std::find( k.begin(), k.end(), issue_kind::vertex_on_triangle ), k.end() );
            }
            {
                surface_mesh_view v = m.view();
                const index_t odd[] = { a, b, c };
                v.segments = odd;
                EXPECT_FALSE( validate_surface( v ) );
            }
        }

        TEST( PlcSegments, InsideTheVolumeAndFromTheBoundary )
        {
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 0.2, 0.3, 0.4 ), b = m.add_vertex( 0.8, 0.6, 0.7 ),
                          c = m.add_vertex( 0.5, 0.6, 0.4 );
            m.add_segment( a, b ); // inside
            m.add_segment( 0, 7 ); // a diagonal of the box
            m.add_segment( 1, c ); // from a corner
            for ( const bool refine : { false, true } )
            {
                const auto g = generate( m.view(), plc( refine ) );
                ASSERT_TRUE( g ) << g.error().message;
                EXPECT_NEAR( volume( g.value().mesh, 0 ), 1.0, 1e-12 );
                for ( index_t s = 0; s < 3; ++s ) expect_segment_kept( g.value().mesh, m, s );
                if ( refine )
                {
                    EXPECT_GT( g.value().mesh.segment_edge_sources.size(), 12u ); // split
                }
                EXPECT_TRUE( validate_mesh( g.value().mesh, m.view() ).is_valid() );
            }
            // Also without the option plc.
            generate_options o = plc( true );
            o.plc = false;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            for ( index_t s = 0; s < 3; ++s ) expect_segment_kept( g.value().mesh, m, s );
        }

        TEST( PlcSegments, PolylineAndThreadCount )
        {
            // A helix.
            test::mesh m = test::box_mesh();
            std::vector<index_t> p;
            for ( int i = 0; i <= 40; ++i )
            {
                const double t = i / 40.0;
                p.push_back(
                    m.add_vertex( 0.5 + 0.3 * std::cos( 12.5 * t ), 0.5 + 0.3 * std::sin( 12.5 * t ), 0.1 + 0.8 * t ) );
            }
            for ( int i = 0; i < 40; ++i )
                m.add_segment( p[ static_cast<std::size_t>( i ) ], p[ static_cast<std::size_t>( i + 1 ) ] );
            generate_options o = plc( true );
            o.threads = 1;
            const auto one = generate( m.view(), o );
            o.threads = 3;
            const auto three = generate( m.view(), o );
            ASSERT_TRUE( one ) << one.error().message;
            ASSERT_TRUE( three ) << three.error().message;
            EXPECT_EQ( one.value().mesh.coordinates, three.value().mesh.coordinates );
            EXPECT_EQ( one.value().mesh.tetrahedra, three.value().mesh.tetrahedra );
            EXPECT_EQ( one.value().mesh.segment_edges, three.value().mesh.segment_edges );
            for ( index_t s = 0; s < 40; ++s ) expect_segment_kept( one.value().mesh, m, s );
        }

        TEST( PlcSegments, OutsideTheMeshedVolume )
        {
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 2, 0, 0 ), b = m.add_vertex( 3, 1, 0 );
            m.add_segment( a, b );
            const auto g = generate( m.view(), plc() );
            ASSERT_FALSE( g );
            EXPECT_EQ( g.error().code, error_code::invalid_input );
            EXPECT_EQ( g.error().stage, failure_stage::region_classification );
            EXPECT_EQ( g.error().elements, std::vector<index_t>{ 0 } );
            const region_seed seeds[] = { { { 0.5, 0.5, 0.5 }, 1 } };
            generate_options o = plc();
            o.region_seeds = seeds;
            const auto s = generate( m.view(), o );
            ASSERT_TRUE( s ) << s.error().message;
            EXPECT_TRUE( s.value().mesh.segment_edges.empty() );
            EXPECT_EQ( validate_mesh( s.value().mesh, m.view() ).uncovered_segments, 1u );
        }

        TEST( PlcSegments, RefineAndCoarsenKeepThem )
        {
            test::mesh m = test::box_mesh();
            const index_t c = m.add_vertex( 0.5, 0.6, 0.4 );
            m.add_segment( 0, 7 );
            m.add_segment( 2, c );
            const auto g = generate( m.view(), plc( true ) );
            ASSERT_TRUE( g ) << g.error().message;
            adapt_options ao;
            ao.refinement.size.global_size = 0.12;
            ao.threads = 2;
            const auto r = refine_mesh( g.value().mesh, m.view(), ao );
            ASSERT_TRUE( r ) << r.error().message;
            coarsen_options co;
            co.size.global_size = 0.5;
            co.threads = 2;
            const auto k = coarsen_mesh( r.value().mesh, m.view(), co );
            ASSERT_TRUE( k ) << k.error().message;
            for ( const tet_mesh* out : { &r.value().mesh, &k.value().mesh } )
                for ( index_t s = 0; s < 2; ++s ) expect_segment_kept( *out, m, s );
            EXPECT_GT( r.value().mesh.segment_edge_sources.size(), g.value().mesh.segment_edge_sources.size() );
            EXPECT_LT( k.value().mesh.segment_edge_sources.size(), r.value().mesh.segment_edge_sources.size() );
        }

        TEST( PlcSegments, AcuteCornersAreProtected )
        {
            // Small angles with the bottom and between two segments.
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 0.9, 0.1, 0.02 );
            const index_t p = m.add_vertex( 0.5, 0.5, 0.5 ), q = m.add_vertex( 0.52, 0.5, 0.9 ),
                          r = m.add_vertex( 0.48, 0.5, 0.9 );
            m.add_segment( 0, a );
            m.add_segment( p, q );
            m.add_segment( p, r );
            const auto g = generate( m.view(), plc( true ) );
            ASSERT_TRUE( g ) << g.error().message;
            const auto& ids = g.value().mesh.diagnostics.protected_vertices;
            EXPECT_NE( std::find( ids.begin(), ids.end(), index_t{ 0 } ), ids.end() );
            EXPECT_NE( std::find( ids.begin(), ids.end(), p ), ids.end() );
            EXPECT_FALSE( g.value().statistics.refinement.budget_exhausted );
            for ( index_t s = 0; s < 3; ++s ) expect_segment_kept( g.value().mesh, m, s );
        }

        TEST( PlcSegments, AnEdgeInsideAMergedFacetStays )
        {
            // A diagonal inside a merged group stays if it is given as a segment.
            test::mesh m = test::box_mesh();
            m.add_segment( 0, 5 );
            generate_options o = plc( true );
            o.merge_coplanar_facets = true;
            const auto g = generate( m.view(), o );
            ASSERT_TRUE( g ) << g.error().message;
            expect_segment_kept( g.value().mesh, m, 0 );
            // The shared edge is not Delaunay: it is flipped unless it is given.
            test::mesh s = test::box_mesh();
            const index_t a = s.add_vertex( 0.2, 0.5, 0.5 ), b = s.add_vertex( 0.5, 0.45, 0.5 ),
                          c = s.add_vertex( 0.8, 0.5, 0.5 ), d = s.add_vertex( 0.5, 0.55, 0.5 );
            s.add_triangle( a, b, c );
            s.add_triangle( a, c, d );
            s.add_segment( a, c );
            for ( const bool refine : { false, true } )
            {
                generate_options so = plc( refine );
                so.merge_coplanar_facets = true;
                const auto sg = generate( s.view(), so );
                ASSERT_TRUE( sg ) << sg.error().message;
                expect_segment_kept( sg.value().mesh, s, 0 );
            }
            test::mesh plain = test::box_mesh();
            const auto h = generate( plain.view(), o );
            ASSERT_TRUE( h );
            EXPECT_TRUE( h.value().mesh.segment_edges.empty() );
        }

        TEST( PlcSegments, ValidationOfTheSegmentEdges )
        {
            test::mesh m = test::box_mesh();
            const index_t c = m.add_vertex( 0.5, 0.5, 0.5 );
            m.add_segment( 0, c );
            const auto g = generate( m.view(), plc( true ) );
            ASSERT_TRUE( g ) << g.error().message;
            ASSERT_GT( g.value().mesh.segment_edge_sources.size(), 1u );
            {
                tet_mesh bad = g.value().mesh; // a gap
                bad.segment_edges.erase( bad.segment_edges.begin(), bad.segment_edges.begin() + 2 );
                bad.segment_edge_sources.erase( bad.segment_edge_sources.begin() );
                const auto rep = validate_mesh( bad, m.view() );
                EXPECT_FALSE( rep.is_valid() );
                EXPECT_EQ( rep.issues.front().kind, mesh_issue_kind::segment_not_covered );
            }
            {
                tet_mesh bad = g.value().mesh; // an end that is not on the segment
                bad.segment_edges[ 0 ] = 3;
                EXPECT_FALSE( validate_mesh( bad, m.view() ).is_valid() );
            }
            {
                tet_mesh bad = g.value().mesh; // the last edge twice
                const std::array<index_t, 2> last{ *( bad.segment_edges.end() - 2 ), bad.segment_edges.back() };
                bad.segment_edges.insert( bad.segment_edges.end(), last.begin(), last.end() );
                bad.segment_edge_sources.push_back( bad.segment_edge_sources.back() );
                EXPECT_FALSE( validate_mesh( bad, m.view() ).is_valid() );
            }
            {
                tet_mesh bad = g.value().mesh; // nothing listed
                bad.segment_edges.clear();
                bad.segment_edge_sources.clear();
                const auto rep = validate_mesh( bad, m.view() );
                EXPECT_TRUE( rep.is_valid() );
                EXPECT_EQ( rep.uncovered_segments, 1u );
            }
        }
    } // namespace
} // namespace tetramesh
