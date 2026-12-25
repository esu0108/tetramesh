#include "tetramesh/refine/candidate_lists.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        candidate make( index_t id, double radius, std::uint64_t order )
        {
            candidate c;
            c.tetrahedron.id = id;
            c.radius = radius;
            c.order = order;
            return c;
        }

        std::vector<index_t> ids( const std::vector<candidate>& candidates )
        {
            std::vector<index_t> out;
            for ( const candidate& c : candidates ) out.push_back( c.tetrahedron.id );
            return out;
        }

        using id_list = std::vector<index_t>;

        TEST( CandidateLists, SplittingKeepsTheOrder )
        {
            std::vector<candidate> list{ make( 1, 5, 3 ), make( 2, 1, 0 ), make( 4, 7, 2 ), make( 7, 2, 1 ) };
            EXPECT_EQ( median_radius( list ), 5 );
            EXPECT_EQ( ids( split_off_first( list, 5 ) ), id_list( { 4 } ) );
            EXPECT_EQ( ids( list ), id_list( { 1, 2, 7 } ) );
            EXPECT_EQ( ids( split_off_after( list, 3 ) ), id_list() );
            EXPECT_EQ( ids( split_off_after( list, 1 ) ), id_list( { 1, 7 } ) );
            EXPECT_EQ( ids( list ), id_list( { 2 } ) );
        }

        TEST( CandidateLists, OutOfBoundsDoNotGoFirst )
        {
            candidate outside = make( 2, 9, 1 );
            outside.in_bounds = false;
            std::vector<candidate> list{ make( 1, 9, 0 ), outside };
            EXPECT_EQ( ids( split_off_first( list, 5 ) ), id_list( { 1 } ) );
            EXPECT_EQ( ids( list ), id_list( { 2 } ) );
        }

        TEST( CandidateLists, QueueOrder )
        {
            const auto tetrahedra = in_queue_order( { make( 1, 0, 3 ), make( 2, 0, 0 ), make( 4, 0, 2 ) } );
            ASSERT_EQ( tetrahedra.size(), 3u );
            EXPECT_EQ( tetrahedra[ 0 ].id, 2u );
            EXPECT_EQ( tetrahedra[ 1 ].id, 4u );
            EXPECT_EQ( tetrahedra[ 2 ].id, 1u );
        }

        TEST( CandidateLists, WaitingCandidates )
        {
            waiting_candidates waiting;
            EXPECT_TRUE( waiting.empty() );
            waiting.hold( { make( 3, 1, 0 ), make( 5, 2, 1 ) }, 4 );
            EXPECT_EQ( ids( waiting.join( { make( 9, 3, 2 ), make( 8, 5, 3 ), make( 3, 1, 4 ) } ) ), id_list( { 8 } ) );
            EXPECT_EQ( ids( waiting.join( { make( 4, 4, 5 ) } ) ), id_list() );
            EXPECT_EQ( waiting.size(), 5u );
            const std::vector<candidate> all = waiting.take( 1 );
            EXPECT_EQ( ids( all ), id_list( { 3, 4, 5, 9 } ) );
            EXPECT_EQ( all[ 0 ].order, 0u ); // the first of the two
            // No limit remains.
            EXPECT_TRUE( waiting.empty() );
            EXPECT_EQ( ids( waiting.join( { make( 1, 100, 6 ) } ) ), id_list() );
        }

        TEST( CandidateLists, HoldingNothingSetsNoLimit )
        {
            waiting_candidates waiting;
            waiting.hold( {}, 1 );
            EXPECT_TRUE( waiting.join( { make( 1, 100, 0 ) } ).empty() );
            EXPECT_EQ( waiting.size(), 1u );
        }
    } // namespace
} // namespace tetramesh::refine
