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
            auto tr = delaunay::triangulation::from_tetrahedra( geometry::point_store( points ), tets );
            EXPECT_TRUE( tr );
            if ( !tr ) return 0;
            std::vector<char> meshed( tr->slot_count(), 1 );
            std::vector<std::int32_t> region( tr->slot_count(), 0 );
            working_mesh mesh{ *tr, faces, edges, meshed, region };
            constraint_table table( mesh );
            std::vector<index_t> all;
            for ( index_t t = 0; t < tr->slot_count(); ++t )
                if ( tr->alive( t ) && !tr->is_ghost( t ) ) all.push_back( t );
            constrained_editor( mesh, table, nullptr ).restore_delaunay( all, []( index_t ) {}, threads );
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
    } // namespace
} // namespace tetramesh::refine
