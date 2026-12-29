// Concurrent read-only queries must give the sequential results.

#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <random>
#include <thread>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        struct query_result
        {
            std::vector<index_t> star;
            std::vector<index_t> neighbors;
            bool edge = false;
            std::vector<index_t> cavity;
        };

        TEST( ConcurrentQueries, MatchTheSequentialResults )
        {
            std::mt19937_64 rng( 5 );
            std::uniform_real_distribution<double> u( -1.0, 1.0 );
            std::vector<geometry::point3d> p( 2000 );
            for ( auto& q : p ) q = { u( rng ), u( rng ), u( rng ) };
            auto built = triangulation::build( p );
            ASSERT_TRUE( built );
            triangulation& tr = built.value();
            // Added before the threads start.
            const std::size_t queries = 400;
            std::vector<index_t> qp;
            for ( std::size_t i = 0; i < queries; ++i )
                qp.push_back( point_editor( tr ).add_interior( { u( rng ) * 0.9, u( rng ) * 0.9, u( rng ) * 0.9 } ) );
            std::vector<index_t> start( queries );
            for ( std::size_t i = 0; i < queries; ++i )
                start[ i ] = tr.incident_tetrahedron( static_cast<index_t>( i % p.size() ) );

            auto run = [ & ]( std::size_t i )
            {
                query_result r;
                const auto v = static_cast<index_t>( i % p.size() );
                tr.star( v, r.star );
                std::sort( r.star.begin(), r.star.end() );
                tr.neighbors( v, r.neighbors );
                r.edge = tr.has_edge( v, static_cast<index_t>( ( i * 7 + 3 ) % p.size() ) );
                index_t s = start[ i ];
                if ( tr.is_ghost( s ) )
                {
                    tr.star( v, r.cavity );
                    s = r.cavity.empty() ? s : r.cavity.front();
                }
                auto c = delaunay::find_cavity( tr, qp[ i ], s,
                                                []( const std::array<index_t, 3>& )
                                                {
                                                    return false;
                                                } );
                r.cavity.clear();
                if ( c && !c.value().blocked ) r.cavity = c.value().tets;
                return r;
            };
            std::vector<query_result> sequential( queries );
            for ( std::size_t i = 0; i < queries; ++i ) sequential[ i ] = run( i );

            constexpr std::size_t threads = 4;
            std::vector<std::vector<query_result>> parallel( threads, std::vector<query_result>( queries ) );
            std::vector<std::thread> pool;
            for ( std::size_t t = 0; t < threads; ++t )
            {
                pool.emplace_back(
                    [ &, t ]
                    {
                        // Each thread in another order: the strides are coprime with the
                        // number of queries.
                        constexpr std::size_t stride[ threads ] = { 1, 3, 7, 11 };
                        for ( std::size_t k = 0; k < queries; ++k )
                        {
                            const std::size_t i = ( k * stride[ t ] + t ) % queries;
                            parallel[ t ][ i ] = run( i );
                        }
                    } );
            }
            for ( auto& th : pool ) th.join();
            for ( std::size_t t = 0; t < threads; ++t )
            {
                for ( std::size_t i = 0; i < queries; ++i )
                {
                    ASSERT_EQ( parallel[ t ][ i ].star, sequential[ i ].star ) << "thread " << t << " query " << i;
                    ASSERT_EQ( parallel[ t ][ i ].neighbors, sequential[ i ].neighbors );
                    ASSERT_EQ( parallel[ t ][ i ].edge, sequential[ i ].edge );
                    ASSERT_EQ( parallel[ t ][ i ].cavity, sequential[ i ].cavity );
                }
            }
            std::size_t nonempty = 0;
            for ( const auto& r : sequential ) nonempty += r.cavity.empty() ? 0u : 1u;
            EXPECT_GT( nonempty, queries / 2 );
        }
    } // namespace
} // namespace tetramesh::delaunay
