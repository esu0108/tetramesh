#include "triangulations.hpp"

#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/refine/constrained_editor.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        using delaunay::triangulation;

        // Pairs of flat tetrahedra on both sides of a triangle, far apart from each other. The
        // Delaunay tetrahedralization of each pair has three tetrahedra around the edge between
        // the apexes instead. Returns how many tetrahedra there are after the restoration.
        std::size_t restore_pairs( std::size_t pairs, bool constrained, unsigned threads )
        {
            std::vector<geometry::point3d> points;
            std::vector<std::array<index_t, 4>> tets;
            face_map faces;
            edge_map edges;
            for ( std::size_t k = 0; k < pairs; ++k )
            {
                const auto a = static_cast<index_t>( points.size() );
                const double x = 10.0 * static_cast<double>( k );
                points.insert(
                    points.end(),
                    { { x, 0, 0 }, { x + 1, 0, 0 }, { x, 1, 0 }, { x + 0.3, 0.3, 0.1 }, { x + 0.3, 0.3, -0.1 } } );
                tets.push_back( { a, a + 1, a + 2, a + 3 } );
                tets.push_back( { a + 1, a, a + 2, a + 4 } );
                if ( constrained ) faces[ { a, a + 1, a + 2 } ] = 0;
            }
            auto tr = triangulation::from_tetrahedra( geometry::point_store( points ), tets );
            EXPECT_TRUE( tr );
            if ( !tr ) return 0;
            std::vector<char> meshed( tr->slot_count(), 1 );
            std::vector<std::int32_t> region( tr->slot_count(), 0 );
            working_mesh mesh{ *tr, faces, edges, meshed, region };
            constraint_table table( mesh );
            std::vector<index_t> all;
            for ( index_t t = 0; t < tr->slot_count(); ++t )
                if ( tr->alive( t ) && !tr->is_ghost( t ) ) all.push_back( t );
            const given_up skipped;
            const splittable_constraints splittable( table, skipped );
            constrained_editor( mesh, table, splittable, nullptr ).restore_delaunay( all, []( index_t ) {}, threads );
            return tr->finite_tetrahedra().size();
        }

        TEST( ConstrainedEditor, RestoresTheDelaunayProperty )
        {
            for ( const unsigned threads : { 1u, 4u } ) EXPECT_EQ( restore_pairs( 1000, false, threads ), 3000u );
        }

        TEST( ConstrainedEditor, KeepsConstraintFaces )
        {
            EXPECT_EQ( restore_pairs( 10, true, 1 ), 20u );
        }

        TEST( ConstrainedEditor, APointWaitsForTheEdgeBetweenUnlessItIsGivenUp )
        {
            const std::uint64_t between = edge_key( 0, 1 );
            for ( const bool is_given_up : { false, true } )
            {
                const test::faces_in_a_plane shape( true );
                auto tr =
                    triangulation::from_tetrahedra( geometry::point_store( shape.points ), shape.tetrahedra ).value();
                face_map faces;
                faces[ { 0, 1, 2 } ] = 0;
                faces[ { 0, 1, 3 } ] = 1;
                edge_map edges;
                edges[ between ] = { 0, 1 };
                std::vector<char> meshed( tr.slot_count(), 1 );
                std::vector<std::int32_t> region( tr.slot_count(), 0 );
                working_mesh mesh{ tr, faces, edges, meshed, region };
                constraint_table table( mesh );
                given_up skipped;
                if ( is_given_up ) skipped.insert( between );
                const splittable_constraints splittable( table, skipped );
                constrained_editor editor( mesh, table, splittable, nullptr );

                std::vector<index_t> around;
                tr.star( 3, around );
                const std::array<index_t, 1> facets{ 1 };
                insert_request r;
                r.point = delaunay::point_editor( tr ).add_interior( shape.point );
                r.start = around.front();
                r.check_encroachment = false;
                r.crossable_facets = facets;
                const insert_outcome outcome = editor.insert( r, []( index_t ) {} );
                EXPECT_EQ( outcome, is_given_up ? insert_outcome::inserted : insert_outcome::encroaches );
                EXPECT_EQ( editor.hit_edges().size(), is_given_up ? 0u : 1u );
                EXPECT_EQ( tr.store().size(), is_given_up ? 6u : 5u );
            }
        }

        TEST( SplittableConstraints, LeaveOutThoseBeingSplit )
        {
            const test::faces_in_a_plane shape( true );
            auto tr = triangulation::from_tetrahedra( geometry::point_store( shape.points ), shape.tetrahedra ).value();
            face_map faces;
            edge_map edges;
            const std::uint64_t a = edge_key( 0, 1 ), b = edge_key( 1, 2 );
            edges[ a ] = { 0, 1 };
            edges[ b ] = { 1, 2 };
            std::vector<char> meshed( tr.slot_count(), 1 );
            std::vector<std::int32_t> region( tr.slot_count(), 0 );
            working_mesh mesh{ tr, faces, edges, meshed, region };
            const constraint_table table( mesh );
            const given_up skipped;
            splittable_constraints splittable( table, skipped );
            {
                const splittable_constraints::split_in_progress outer( splittable, a );
                {
                    const splittable_constraints::split_in_progress inner( splittable, b );
                    EXPECT_FALSE( splittable( a ) || splittable( b ) );
                }
                EXPECT_TRUE( !splittable( a ) && splittable( b ) );
            }
            EXPECT_TRUE( splittable( a ) && splittable( b ) );
            EXPECT_FALSE( splittable( edge_key( 0, 3 ) ) );
        }
    } // namespace
} // namespace tetramesh::refine
