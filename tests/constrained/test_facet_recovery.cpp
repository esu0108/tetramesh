#include "meshes.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/delaunay/validate.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    namespace
    {
        using delaunay::triangulation;
        using geometry::point3d;
        using geometry::sign;

        std::vector<point3d> points_of( const test::mesh& m )
        {
            std::vector<point3d> p;
            for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
                p.push_back( { m.coords[ i ], m.coords[ i + 1 ], m.coords[ i + 2 ] } );
            return p;
        }

        // Schoenhardt's twisted prism: it has no tetrahedralization without added points.
        test::mesh schoenhardt_mesh( double twist_deg = 30.0 )
        {
            test::mesh m;
            const double pi = std::acos( -1.0 );
            for ( int level = 0; level < 2; ++level )
            {
                for ( int i = 0; i < 3; ++i )
                {
                    const double a = 2 * pi * i / 3 + ( level == 1 ? twist_deg * pi / 180 : 0.0 );
                    m.coords.insert( m.coords.end(),
                                     { std::cos( a ), std::sin( a ), static_cast<double>( level ) * 1.5 } );
                }
            }
            auto tri = [ &m ]( index_t a, index_t b, index_t c )
            {
                m.tris.insert( m.tris.end(), { a, b, c } );
            };
            tri( 0, 2, 1 ); // bottom
            tri( 3, 4, 5 ); // top
            for ( index_t i = 0; i < 3; ++i )
            {
                const index_t j = ( i + 1 ) % 3;
                // The quadrilateral ( i, j, j + 3, i + 3 ).
                tri( i, j, j + 3 );
                tri( i, j + 3, i + 3 );
            }
            return m;
        }

        struct shape
        {
            std::string name;
            test::mesh m;
        };

        std::vector<shape> shapes()
        {
            test::mesh two = test::box_mesh();
            two.append( test::box_mesh( 1.5, 0.2, 0.1, 0.5, 0.5, 0.5 ) );
            return {
                { "tetrahedron", test::tetrahedron_mesh() },
                { "cube", test::box_mesh() },
                { "thin slab", test::box_mesh( 0, 0, 0, 100, 3, 0.01 ) },
                { "sphere", test::uv_sphere_mesh( 8, 16 ) },
                { "hollow box", test::hollow_box_mesh() },
                { "two boxes", two },
                { "star prism", test::star_prism_mesh() },
                { "needle cone", test::needle_cone_mesh() },
                { "flat star", test::star_prism_mesh( 7, 3.0, 0.4, 0.05 ) },
                { "schoenhardt", schoenhardt_mesh() },
                { "schoenhardt 50", schoenhardt_mesh( 50.0 ) },
                { "tall star", test::star_prism_mesh( 5, 2.0, 0.7, 6.0 ) },
            };
        }

        using edge = std::pair<index_t, index_t>;
        edge undirected( index_t a, index_t b )
        {
            return { std::min( a, b ), std::max( a, b ) };
        }

        // The faces of each facet are in the triangulation and in its plane, and meet at all
        // edges except the pieces of its border. facet_of: empty if each triangle is a facet.
        void check_facets( const triangulation& tr, const test::mesh& m, std::span<const index_t> facet_of,
                           const segment_recovery_result& segs, const facet_recovery_result& fr,
                           const std::string& name )
        {
            std::set<support::triple> faces;
            std::set<edge> edges;
            for ( const auto& t : tr.finite_tetrahedra() )
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    faces.insert( support::sorted( support::inward_face( t, i ) ) );
                    for ( std::size_t j = i + 1; j < 4; ++j ) edges.insert( undirected( t[ i ], t[ j ] ) );
                }
            std::map<edge, const segment_chain*> chains;
            for ( const auto& ch : segs.chains )
            {
                chains[ undirected( ch.seg.a, ch.seg.b ) ] = &ch;
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                    ASSERT_TRUE( edges.count( undirected( ch.vertices[ k ], ch.vertices[ k + 1 ] ) ) )
                        << name << ": segment edge lost";
            }
            std::map<index_t, std::map<edge, int>> uses; // facet -> edge -> how many more faces it needs
            std::map<index_t, support::triple> corners;
            for ( index_t t = 0; 3 * std::size_t{ t } < m.tris.size(); ++t )
            {
                const index_t f = facet_of.empty() ? t : facet_of[ t ];
                corners[ f ] = { m.tris[ 3 * t ], m.tris[ 3 * t + 1 ], m.tris[ 3 * t + 2 ] };
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const auto it = chains.find( undirected( m.tris[ 3 * t + e ], m.tris[ 3 * t + ( e + 1 ) % 3 ] ) );
                    if ( it == chains.end() ) continue;
                    const auto& v = it->second->vertices;
                    for ( std::size_t k = 0; k + 1 < v.size(); ++k ) ++uses[ f ][ undirected( v[ k ], v[ k + 1 ] ) ];
                }
            }
            ASSERT_EQ( fr.faces.size(), fr.face_facet.size() );
            for ( std::size_t i = 0; i < fr.faces.size(); ++i )
            {
                const support::triple& f = fr.faces[ i ];
                ASSERT_TRUE( faces.count( support::sorted( f ) ) ) << name << ": no face of the triangulation";
                const auto [ a, b, c ] = corners.at( fr.face_facet[ i ] );
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    ASSERT_EQ( geometry::orient3d( tr.store(), a, b, c, f[ e ] ), sign::zero ) << name;
                    const edge k = undirected( f[ e ], f[ ( e + 1 ) % 3 ] );
                    --uses[ fr.face_facet[ i ] ].emplace( k, 2 ).first->second;
                }
            }
            for ( const auto& [ f, missing ] : uses )
                for ( const auto& [ k, n ] : missing ) ASSERT_EQ( n, 0 ) << name << ": facet " << f << " has a gap";
        }

        TEST( FacetRecovery, AllTestShapes )
        {
            for ( const auto& s : shapes() )
            {
                SCOPED_TRACE( s.name );
                const auto pts = points_of( s.m );
                auto tr = triangulation::build( pts );
                ASSERT_TRUE( tr ) << tr.error().message;
                auto segs = recover_segments( tr.value(), segments_of_triangles( s.m.tris ) );
                ASSERT_TRUE( segs ) << segs.error().message;
                auto fr = recover_facets( tr.value(), s.m.tris, {}, segs.value() );
                ASSERT_TRUE( fr ) << s.name << ": " << fr.error().message;
                const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::structure );
                ASSERT_TRUE( chk.ok ) << s.name << ": " << chk.message;
                check_facets( tr.value(), s.m, {}, segs.value(), fr.value(), s.name );
            }
        }

        TEST( FacetRecovery, SchoenhardtNeedsPoints )
        {
            for ( const double twist : { 30.0, 50.0 } )
            {
                const auto m = schoenhardt_mesh( twist );
                auto tr = triangulation::build( points_of( m ) );
                ASSERT_TRUE( tr );
                auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
                ASSERT_TRUE( segs );
                auto fr = recover_facets( tr.value(), m.tris, {}, segs.value() );
                ASSERT_TRUE( fr ) << fr.error().message;
                const std::size_t points = segs->statistics.steiner_points + fr->statistics.steiner_points;
                EXPECT_GT( points, 0u ) << twist;
                EXPECT_LE( points, 4u ) << twist;
            }
        }

        TEST( FacetRecovery, LargerSphereAndStar )
        {
            for ( const auto& m : { test::uv_sphere_mesh( 20, 40 ), test::star_prism_mesh( 40, 2.0, 1.6, 1.0 ) } )
            {
                auto tr = triangulation::build( points_of( m ) );
                ASSERT_TRUE( tr );
                auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
                ASSERT_TRUE( segs ) << segs.error().message;
                auto fr = recover_facets( tr.value(), m.tris, {}, segs.value() );
                ASSERT_TRUE( fr ) << fr.error().message;
                ASSERT_TRUE( delaunay::check_triangulation( tr.value(), delaunay::check_level::structure ).ok );
                check_facets( tr.value(), m, {}, segs.value(), fr.value(), "larger" );
            }
        }

        void recover_and_check( const test::mesh& m, const std::string& name,
                                facet_recovery_statistics* stats = nullptr )
        {
            auto tr = triangulation::build( points_of( m ) );
            ASSERT_TRUE( tr ) << name;
            auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
            ASSERT_TRUE( segs ) << name << ": " << segs.error().message;
            auto fr = recover_facets( tr.value(), m.tris, {}, segs.value() );
            ASSERT_TRUE( fr ) << name << ": " << fr.error().message;
            const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::structure );
            ASSERT_TRUE( chk.ok ) << name << ": " << chk.message;
            check_facets( tr.value(), m, {}, segs.value(), fr.value(), name );
            if ( stats != nullptr ) *stats = fr.value().statistics;
        }

        TEST( FacetRecovery, StackedSlabs )
        {
            std::size_t missing = 0, facets = 0, points = 0;
            for ( unsigned seed = 0; seed < 12; ++seed )
            {
                facet_recovery_statistics st;
                recover_and_check( test::stacked_slabs_mesh( seed, 5 ), "slabs " + std::to_string( seed ), &st );
                if ( HasFatalFailure() ) return;
                missing += st.initially_missing;
                facets += st.facets;
                points += st.steiner_points;
            }
            EXPECT_GT( missing, 50u );
            // Flips are enough for most.
            EXPECT_LT( 10 * points, missing ) << facets;
        }

        // The sides of a prism over a polygon, with the bottom and the top as one facet each.
        struct prism
        {
            test::mesh m;
            std::vector<index_t> facet_of;
            std::vector<segment> segments;
        };
        prism prism_over( const std::vector<std::array<double, 2>>& polygon, const std::vector<support::triple>& bottom,
                          double height )
        {
            prism p;
            const auto n = static_cast<index_t>( polygon.size() );
            for ( const double z : { 0.0, height } )
                for ( const auto& [ x, y ] : polygon ) p.m.coords.insert( p.m.coords.end(), { x, y, z } );
            const auto add = [ & ]( index_t a, index_t b, index_t c, index_t facet )
            {
                p.m.tris.insert( p.m.tris.end(), { a, b, c } );
                p.facet_of.push_back( facet );
            };
            const auto k = static_cast<index_t>( bottom.size() );
            for ( const auto& [ a, b, c ] : bottom ) add( a, c, b, 0 );
            for ( const auto& [ a, b, c ] : bottom ) add( n + a, n + b, n + c, k );
            for ( index_t i = 0; i < n; ++i )
            {
                const index_t j = ( i + 1 ) % n;
                const auto facet = static_cast<index_t>( p.facet_of.size() );
                add( i, j, n + j, facet );
                add( i, n + j, n + i, facet );
                p.segments.insert( p.segments.end(), { { std::min( i, j ), std::max( i, j ) },
                                                       { std::min( n + i, n + j ), std::max( n + i, n + j ) },
                                                       { i, n + i } } );
            }
            return p;
        }

        prism l_shaped_prism()
        {
            return prism_over( { { 0, 0 }, { 4, 0 }, { 4, 1 }, { 1, 1 }, { 1, 4 }, { 0, 4 } },
                               { { 0, 1, 2 }, { 0, 2, 3 }, { 0, 3, 4 }, { 0, 4, 5 } }, 0.5 );
        }

        // The edges between the triangles of a facet need not be recovered, and faces beside it
        // do not count.
        TEST( FacetRecovery, FacetsOfSeveralTriangles )
        {
            const prism p = l_shaped_prism();
            for ( unsigned seed = 0; seed < 20; ++seed )
            {
                std::vector<point3d> points = points_of( p.m );
                std::mt19937_64 rng( seed );
                std::uniform_real_distribution<double> u( -0.5, 4.5 ), height( -0.4, 0.9 );
                for ( int k = 0; k < 60; ++k ) points.push_back( { u( rng ), u( rng ), height( rng ) } );
                auto tr = triangulation::build( points );
                ASSERT_TRUE( tr );
                auto segs = recover_segments( tr.value(), p.segments );
                ASSERT_TRUE( segs ) << seed << ": " << segs.error().message;
                auto fr = recover_facets( tr.value(), p.m.tris, p.facet_of, segs.value() );
                ASSERT_TRUE( fr ) << seed << ": " << fr.error().message;
                EXPECT_EQ( fr->statistics.facets, 8u );
                EXPECT_GT( fr->statistics.initially_missing, 0u );
                const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::structure );
                ASSERT_TRUE( chk.ok ) << seed << ": " << chk.message;
                check_facets( tr.value(), p.m, p.facet_of, segs.value(), fr.value(),
                              "prism " + std::to_string( seed ) );
                if ( HasFatalFailure() ) return;
            }
        }

        TEST( FacetRecovery, SegmentsInsideFacetsStay )
        {
            prism p = l_shaped_prism();
            p.segments.push_back( { 0, 3 } );
            std::vector<point3d> points = points_of( p.m );
            // The Delaunay triangulation of the bottom has the other diagonal.
            points.push_back( { 0.5, 0.5, 1e-3 } );
            auto tr = triangulation::build( points );
            ASSERT_TRUE( tr );
            auto segs = recover_segments( tr.value(), p.segments );
            ASSERT_TRUE( segs ) << segs.error().message;
            auto fr = recover_facets( tr.value(), p.m.tris, p.facet_of, segs.value() );
            ASSERT_TRUE( fr ) << fr.error().message;
            check_facets( tr.value(), p.m, p.facet_of, segs.value(), fr.value(), "prism" );
        }

        TEST( FacetRecovery, EdgesWithoutSegments )
        {
            const auto m = test::box_mesh();
            auto tr = triangulation::build( points_of( m ) );
            ASSERT_TRUE( tr );
            auto list = segments_of_triangles( m.tris );
            list.pop_back();
            auto segs = recover_segments( tr.value(), list );
            ASSERT_TRUE( segs );
            const auto fr = recover_facets( tr.value(), m.tris, {}, segs.value() );
            ASSERT_FALSE( fr );
            EXPECT_EQ( fr.error().code, error_code::invalid_input );
        }

        TEST( FacetRecovery, BudgetExhaustionIsReported )
        {
            // Only points inside of facets make it possible.
            const auto m = test::stacked_slabs_mesh( 67, 8 );
            auto tr = triangulation::build( points_of( m ) );
            ASSERT_TRUE( tr );
            auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
            ASSERT_TRUE( segs );
            facet_recovery_options options;
            options.max_steiner_points = 1;
            const auto fr = recover_facets( tr.value(), m.tris, {}, segs.value(), options );
            ASSERT_FALSE( fr );
            EXPECT_EQ( fr.error().code, error_code::boundary_recovery_failure );
            EXPECT_EQ( fr.error().stage, failure_stage::facet_recovery );
            EXPECT_FALSE( fr.error().elements.empty() );
        }

        TEST( ReplaceTetrahedra, InwardFaceOrientation )
        {
            std::mt19937_64 rng( 1 );
            std::uniform_real_distribution<double> g( -1, 1 );
            std::vector<point3d> p( 60 );
            for ( auto& q : p ) q = { g( rng ), g( rng ), g( rng ) };
            auto tr = triangulation::build( p );
            ASSERT_TRUE( tr );
            for ( const auto& t : tr.value().finite_tetrahedra() )
            {
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const auto f = support::inward_face( t, i );
                    ASSERT_EQ( geometry::orient3d( tr.value().store(), f[ 0 ], f[ 1 ], f[ 2 ],
                                                   t[ static_cast<std::size_t>( i ) ] ),
                               sign::positive );
                }
            }
        }

        TEST( ReplaceTetrahedra, AcceptsValidAndRejectsInvalidReplacements )
        {
            std::mt19937_64 rng( 2 );
            std::uniform_real_distribution<double> g( -1, 1 );
            std::vector<point3d> p( 40 );
            for ( auto& q : p ) q = { g( rng ), g( rng ), g( rng ) };
            auto built = triangulation::build( p );
            ASSERT_TRUE( built );
            triangulation& tr = built.value();
            // The finite star of an interior vertex.
            index_t center = invalid_index;
            std::vector<index_t> region;
            for ( index_t v = 0; v < p.size() && center == invalid_index; ++v )
            {
                std::vector<index_t> all, fin;
                tr.star( v, fin );
                bool interior = true;
                for ( index_t t : fin )
                    for ( index_t a : tr.tet( t ).adj )
                        if ( tr.is_ghost( a >> 2 ) && std::find( tr.tet( a >> 2 ).v.begin(), tr.tet( a >> 2 ).v.end(),
                                                                 v ) != tr.tet( a >> 2 ).v.end() )
                            interior = false;
                if ( interior && fin.size() >= 4 )
                {
                    center = v;
                    region = fin;
                }
            }
            ASSERT_NE( center, invalid_index );
            std::vector<std::array<index_t, 4>> same;
            for ( index_t t : region ) same.push_back( tr.tet( t ).v );

            // A negatively oriented tetrahedron.
            auto bad = same;
            std::swap( bad[ 0 ][ 0 ], bad[ 0 ][ 1 ] );
            EXPECT_FALSE( tr.replace_tetrahedra( region, bad ) );
            // A missing tetrahedron.
            auto missing = same;
            missing.pop_back();
            EXPECT_FALSE( tr.replace_tetrahedra( region, missing ) );
            // A duplicate.
            auto dup = same;
            dup.push_back( dup[ 0 ] );
            EXPECT_FALSE( tr.replace_tetrahedra( region, dup ) );
            // Two copies of a tetrahedron elsewhere.
            {
                std::set<index_t> near( region.begin(), region.end() );
                for ( index_t t : region )
                    for ( index_t a : tr.tet( t ).adj ) near.insert( a >> 2 );
                index_t far = invalid_index;
                for ( index_t t = 0; t < tr.slot_count() && far == invalid_index; ++t )
                    if ( tr.alive( t ) && !tr.is_ghost( t ) && !near.count( t ) ) far = t;
                ASSERT_NE( far, invalid_index );
                auto twice = same;
                twice.push_back( tr.tet( far ).v );
                twice.push_back( tr.tet( far ).v );
                EXPECT_FALSE( tr.replace_tetrahedra( region, twice ) );
            }
            // The cone from an outer vertex over the faces of a tetrahedron: the right
            // boundary, but some orientations are negative.
            {
                const index_t t0 = region[ 0 ];
                const auto tv = tr.tet( t0 ).v;
                index_t e = invalid_index;
                for ( index_t v = 0; v < p.size() && e == invalid_index; ++v )
                {
                    if ( std::find( tv.begin(), tv.end(), v ) != tv.end() ) continue;
                    bool generic = true;
                    for ( std::size_t i = 0; i < 4; ++i )
                    {
                        const auto f = support::inward_face( tv, i );
                        generic = generic && geometry::orient3d( tr.store(), f[ 0 ], f[ 1 ], f[ 2 ], v ) != sign::zero;
                    }
                    if ( generic ) e = v;
                }
                ASSERT_NE( e, invalid_index );
                std::vector<std::array<index_t, 4>> cone;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const auto f = support::inward_face( tv, i );
                    cone.push_back( { f[ 0 ], f[ 1 ], f[ 2 ], e } );
                }
                const index_t single[] = { t0 };
                EXPECT_FALSE( tr.replace_tetrahedra( single, cone ) );
            }
            EXPECT_FALSE( tr.replace_tetrahedra( region, {} ) );
            // Nothing has changed.
            ASSERT_TRUE( delaunay::check_triangulation( tr ).ok );

            // The same tetrahedra are valid.
            ASSERT_TRUE( tr.replace_tetrahedra( region, same ) );
            const auto chk = delaunay::check_triangulation( tr, delaunay::check_level::global );
            EXPECT_TRUE( chk.ok ) << chk.message;
        }
    } // namespace
} // namespace tetramesh::constrained
