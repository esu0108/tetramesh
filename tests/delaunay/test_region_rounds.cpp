// Insertion in parallel rounds: the Delaunay triangulation is unique, so the result must
// equal the sequential one, for any number of threads.

#include "triangulations.hpp"

#include "tetramesh/delaunay/cavity.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/validate.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/rounds/region_round.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <random>
#include <tuple>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    namespace
    {
        using geometry::point3d;
        using key = std::array<std::tuple<double, double, double>, 4>;

        // Independent of the ids.
        std::vector<key> canonical( const triangulation& tr )
        {
            std::vector<key> out;
            for ( const auto& t : tr.finite_tetrahedra() )
            {
                key k;
                for ( int i = 0; i < 4; ++i )
                {
                    const point3d& p = tr.store().approx( t[ static_cast<std::size_t>( i ) ] );
                    k[ static_cast<std::size_t>( i ) ] = { p[ 0 ], p[ 1 ], p[ 2 ] };
                }
                std::sort( k.begin(), k.end() );
                out.push_back( k );
            }
            std::sort( out.begin(), out.end() );
            return out;
        }

        std::vector<point3d> cube_corners( double r )
        {
            std::vector<point3d> p;
            for ( int i = 0; i < 8; ++i ) p.push_back( { i & 1 ? r : -r, i & 2 ? r : -r, i & 4 ? r : -r } );
            return p;
        }

        std::vector<point3d> random_points( std::size_t n, double r, unsigned seed )
        {
            std::mt19937_64 rng( seed );
            std::vector<point3d> p( n );
            for ( auto& q : p )
            {
                // The same with every standard library.
                auto u = [ & ]()
                {
                    return ( static_cast<double>( rng() >> 11 ) * 0x1p-53 * 2.0 - 1.0 ) * r;
                };
                q = { u(), u(), u() };
            }
            return p;
        }

        // False if the cavity reaches another region.
        bool insert_point( editing::constrained_mesh& mesh, index_t p, index_t near, triangulation::tet_predicate owned,
                           triangulation::region_context* region )
        {
            const search_region own{ owned };
            const auto cavity =
                delaunay::find_cavity( mesh.tr(), p, near, test::no_constraint, {}, {}, owned ? &own : nullptr );
            EXPECT_TRUE( cavity ) << cavity.error().message;
            if ( !cavity || cavity->foreign ) return false;
            const bool is_inserted = mesh.insert( p, *cavity, region ).has_value();
            EXPECT_TRUE( is_inserted );
            return is_inserted;
        }

        // Returns the number of points inserted in the rounds.
        std::size_t insert_in_rounds( editing::constrained_mesh& mesh, std::vector<point3d> points, std::size_t regions,
                                      unsigned threads )
        {
            const triangulation& tr = mesh.tr();
            std::size_t in_rounds = 0;
            for ( std::size_t round_no = 0; round_no < 3; ++round_no )
            {
                rounds::region_round round( mesh, points, regions, round_no, threads );
                std::vector<std::vector<point3d>> work( regions ), left( regions );
                for ( const point3d& q : points ) work[ round.region_of( q ) ].push_back( q );
                // Chosen before anything changes.
                std::vector<index_t> start( regions, invalid_index );
                for ( std::size_t k = 0; k < regions; ++k )
                    for ( index_t t = 0; t < tr.slot_count(); ++t )
                        if ( tr.alive( t ) && !tr.is_ghost( t ) && round.region( k ).owns( tr.tet( t ).v ) )
                            start[ k ] = t;
                std::vector<std::size_t> tet_slots, point_slots;
                for ( const auto& w : work )
                {
                    point_slots.push_back( w.size() );
                    tet_slots.push_back( 12 * w.size() + 512 );
                }
                round.begin( tet_slots, point_slots );
                round.for_each_region(
                    [ & ]( std::size_t k )
                    {
                        const rounds::round_region region = round.region( k );
                        auto& context = *region.context;
                        const auto owned = [ & ]( index_t t )
                        {
                            return tr.alive( t ) && region.owns( tr.tet( t ).v );
                        };
                        index_t near = start[ k ];
                        for ( const point3d& q : work[ k ] )
                        {
                            const index_t p = near == invalid_index ? near : mesh.points( &context ).add_interior( q );
                            if ( p != invalid_index )
                            {
                                ( *region.vertex_region )[ p ] = region.id;
                                if ( insert_point( mesh, p, near, owned, &context ) )
                                {
                                    near = tr.incident_tetrahedron( p );
                                    continue;
                                }
                                ( *region.vertex_region )[ p ] = rounds::no_region;
                                mesh.points( &context ).remove_last();
                            }
                            left[ k ].push_back( q );
                        }
                    } );
                round.end();
                in_rounds += points.size();
                points.clear();
                for ( const auto& l : left ) points.insert( points.end(), l.begin(), l.end() );
                in_rounds -= points.size();
            }
            mesh.compact();
            index_t near = 0;
            for ( const point3d& q : points )
            {
                while ( !tr.alive( near ) || tr.is_ghost( near ) ) ++near;
                const index_t p = mesh.points().add_interior( q );
                EXPECT_TRUE( insert_point( mesh, p, near, {}, nullptr ) );
                near = tr.incident_tetrahedron( p );
                if ( tr.is_ghost( near ) ) near = 0;
            }
            return in_rounds;
        }

        TEST( RegionRounds, BoundsDoNotChangeTheCavity )
        {
            auto built = triangulation::build( random_points( 2000, 1, 3 ) );
            ASSERT_TRUE( built );
            triangulation& tr = *built;
            // The region x < 0.
            const auto owned = [ & ]( index_t t )
            {
                return std::ranges::all_of( tr.tet( t ).v,
                                            [ & ]( index_t v )
                                            {
                                                return v == infinite_vertex || tr.store().approx( v )[ 0 ] < 0;
                                            } );
            };
            geometry::bounding_box bounds;
            bounds.include( point3d{ -1, -1, -1 } );
            bounds.include( point3d{ 0, 1, 1 } );
            const search_region unbounded{ owned }, bounded{ owned, bounds };
            std::size_t inside = 0, foreign = 0;
            for ( index_t t = 0; t < tr.slot_count(); t += 3 )
            {
                if ( !tr.alive( t ) || tr.is_ghost( t ) || !owned( t ) ) continue;
                point3d center{ 0, 0, 0 };
                for ( const index_t v : tr.tet( t ).v )
                    for ( std::size_t k = 0; k < 3; ++k ) center[ k ] += tr.store().approx( v )[ k ] / 4;
                const index_t p = point_editor( tr ).add_interior( center );
                const auto without = delaunay::find_cavity( tr, p, t, test::no_constraint, {}, {}, &unbounded );
                const auto with = delaunay::find_cavity( tr, p, t, test::no_constraint, {}, {}, &bounded );
                point_editor( tr ).remove_last();
                ASSERT_TRUE( without && with );
                EXPECT_EQ( without->foreign, with->foreign );
                EXPECT_EQ( without->tets, with->tets );
                ++( with->foreign ? foreign : inside );
            }
            EXPECT_GT( inside, 100u );
            EXPECT_GT( foreign, 100u );
        }

        TEST( RegionRounds, EqualsTheSequentialTriangulation )
        {
            std::vector<point3d> base = cube_corners( 1.0 );
            const auto inner = random_points( 5000, 0.99, 1 );
            base.insert( base.end(), inner.begin(), inner.end() );
            const auto added = random_points( 15000, 0.99, 2 );
            std::vector<point3d> all = base;
            all.insert( all.end(), added.begin(), added.end() );
            const auto reference = triangulation::build( all );
            ASSERT_TRUE( reference );

            auto built = triangulation::build( base );
            ASSERT_TRUE( built );
            editing::constrained_mesh mesh( std::move( *built ), {}, {}, {} );
            const triangulation& tr = mesh.tr();
            EXPECT_GT( insert_in_rounds( mesh, added, 4, 4 ), added.size() / 2 );
            EXPECT_EQ( tr.store().size(), all.size() );
            const auto check = check_triangulation( tr, check_level::local );
            EXPECT_TRUE( check.ok ) << check.message;
            EXPECT_EQ( canonical( tr ), canonical( *reference ) );
        }

        TEST( RegionRounds, DoesNotDependOnTheThreadCount )
        {
            // Cospherical points: the ids must not depend on the threads.
            std::vector<point3d> base = cube_corners( 10.0 ), added;
            for ( int i = -9; i <= 9; ++i )
                for ( int j = -9; j <= 9; ++j )
                    for ( int k = -9; k <= 9; ++k )
                        ( ( i + j + k ) % 2 == 0 ? base : added )
                            .push_back( { double( i ), double( j ), double( k ) } );
            std::vector<std::array<index_t, 4>> tets;
            std::vector<std::array<double, 3>> coordinates;
            for ( unsigned threads : { 1u, 2u, 3u } )
            {
                auto built = triangulation::build( base );
                ASSERT_TRUE( built );
                editing::constrained_mesh mesh( std::move( *built ), {}, {}, {} );
                const triangulation& tr = mesh.tr();
                EXPECT_GT( insert_in_rounds( mesh, added, 4, threads ), 0u );
                const auto check = check_triangulation( tr, check_level::local );
                EXPECT_TRUE( check.ok ) << check.message;
                std::vector<std::array<double, 3>> c;
                for ( index_t v = 0; v < tr.store().size(); ++v )
                {
                    const point3d& p = tr.store().approx( v );
                    c.push_back( { p[ 0 ], p[ 1 ], p[ 2 ] } );
                }
                if ( threads == 1 )
                {
                    tets = tr.finite_tetrahedra();
                    coordinates = c;
                }
                EXPECT_EQ( tr.finite_tetrahedra(), tets );
                EXPECT_EQ( c, coordinates );
            }
        }
    } // namespace
} // namespace tetramesh::delaunay
