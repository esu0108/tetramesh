#include "meshes.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/constrained/facet_recovery.hpp"
#include "tetramesh/delaunay/validate.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <set>
#include <string>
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

        // Computed from the tetrahedra alone.
        void check_facets( const triangulation& tr, const test::mesh& m, const segment_recovery_result& segs,
                           const facet_recovery_result& fr, const std::string& name )
        {
            std::set<std::array<index_t, 3>> faces;
            std::set<std::pair<index_t, index_t>> edges;
            for ( const auto& t : tr.finite_tetrahedra() )
            {
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    auto f = support::inward_face( t, i );
                    std::sort( f.begin(), f.end() );
                    faces.insert( f );
                    for ( std::size_t j = i + 1; j < 4; ++j )
                    {
                        const index_t a = t[ i ], b = t[ j ];
                        edges.insert( { std::min( a, b ), std::max( a, b ) } );
                    }
                }
            }
            for ( const auto& ch : segs.chains )
            {
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                {
                    const index_t a = ch.vertices[ k ], b = ch.vertices[ k + 1 ];
                    ASSERT_TRUE( edges.count( { std::min( a, b ), std::max( a, b ) } ) )
                        << name << ": segment edge lost";
                }
            }
            std::set<std::array<index_t, 3>> reported( fr.faces.begin(), fr.faces.end() );
            std::size_t total = 0;
            for ( std::size_t fi = 0; fi < m.tris.size() / 3; ++fi )
            {
                std::set<index_t> chain;
                for ( int e = 0; e < 3; ++e )
                {
                    index_t a = m.tris[ 3 * fi + static_cast<std::size_t>( e ) ];
                    index_t b = m.tris[ 3 * fi + static_cast<std::size_t>( ( e + 1 ) % 3 ) ];
                    if ( a > b ) std::swap( a, b );
                    bool found = false;
                    for ( const auto& ch : segs.chains )
                    {
                        if ( ch.seg.a == a && ch.seg.b == b )
                        {
                            chain.insert( ch.vertices.begin(), ch.vertices.end() );
                            found = true;
                        }
                    }
                    ASSERT_TRUE( found ) << name;
                }
                std::size_t count = 0;
                for ( const auto& f : faces )
                {
                    if ( chain.count( f[ 0 ] ) && chain.count( f[ 1 ] ) && chain.count( f[ 2 ] ) )
                    {
                        ++count;
                        ASSERT_TRUE( reported.count( f ) ) << name << ": facet face not reported";
                        ASSERT_EQ( geometry::orient3d( tr.store(), m.tris[ 3 * fi ], m.tris[ 3 * fi + 1 ],
                                                       m.tris[ 3 * fi + 2 ], f[ 0 ] ),
                                   sign::zero );
                    }
                }
                ASSERT_EQ( count, chain.size() - 2 ) << name << ": facet " << fi << " not triangulated";
                total += count;
            }
            EXPECT_EQ( total, fr.faces.size() ) << name;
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
                auto fr = recover_facets( tr.value(), s.m.tris, segs.value() );
                ASSERT_TRUE( fr ) << s.name << ": " << fr.error().message;
                const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::structure );
                ASSERT_TRUE( chk.ok ) << s.name << ": " << chk.message;
                check_facets( tr.value(), s.m, segs.value(), fr.value(), s.name );
            }
        }

        TEST( FacetRecovery, SchoenhardtNeedsCavityWork )
        {
            const auto m = schoenhardt_mesh();
            auto tr = triangulation::build( points_of( m ) );
            ASSERT_TRUE( tr );
            auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
            ASSERT_TRUE( segs );
            auto fr = recover_facets( tr.value(), m.tris, segs.value() );
            ASSERT_TRUE( fr ) << fr.error().message;
            EXPECT_GT( segs.value().statistics.steiner_points + fr.value().statistics.initially_missing, 0u );
        }

        TEST( FacetRecovery, LargerSphereAndStar )
        {
            for ( const auto& m : { test::uv_sphere_mesh( 20, 40 ), test::star_prism_mesh( 40, 2.0, 1.6, 1.0 ) } )
            {
                auto tr = triangulation::build( points_of( m ) );
                ASSERT_TRUE( tr );
                auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
                ASSERT_TRUE( segs ) << segs.error().message;
                auto fr = recover_facets( tr.value(), m.tris, segs.value() );
                ASSERT_TRUE( fr ) << fr.error().message;
                ASSERT_TRUE( delaunay::check_triangulation( tr.value(), delaunay::check_level::structure ).ok );
                check_facets( tr.value(), m, segs.value(), fr.value(), "larger" );
            }
        }

        void recover_and_check( const test::mesh& m, const std::string& name,
                                facet_recovery_statistics* stats = nullptr )
        {
            auto tr = triangulation::build( points_of( m ) );
            ASSERT_TRUE( tr ) << name;
            auto segs = recover_segments( tr.value(), segments_of_triangles( m.tris ) );
            ASSERT_TRUE( segs ) << name << ": " << segs.error().message;
            auto fr = recover_facets( tr.value(), m.tris, segs.value() );
            ASSERT_TRUE( fr ) << name << ": " << fr.error().message;
            const auto chk = delaunay::check_triangulation( tr.value(), delaunay::check_level::structure );
            ASSERT_TRUE( chk.ok ) << name << ": " << chk.message;
            check_facets( tr.value(), m, segs.value(), fr.value(), name );
            if ( stats != nullptr ) *stats = fr.value().statistics;
        }

        TEST( FacetRecovery, StackedSlabs )
        {
            std::size_t missing = 0;
            for ( unsigned seed = 0; seed < 12; ++seed )
            {
                facet_recovery_statistics st;
                recover_and_check( test::stacked_slabs_mesh( seed, 5 ), "slabs " + std::to_string( seed ), &st );
                if ( HasFatalFailure() ) return;
                EXPECT_EQ( st.cavities, st.initially_missing );
                missing += st.initially_missing;
            }
            EXPECT_GT( missing, 100u ); // the cavities were used
        }

        // A seed that needs an expanded cavity with a face of an earlier facet inside.
        TEST( FacetRecovery, ExpansionAndWalls )
        {
            facet_recovery_statistics st;
            recover_and_check( test::stacked_slabs_mesh( 73, 8 ), "slabs 73", &st );
            EXPECT_GT( st.expansions, 0u );
            EXPECT_GT( st.cavities_with_walls, 0u );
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
