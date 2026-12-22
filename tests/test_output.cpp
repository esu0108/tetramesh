#include "meshes.hpp"

#include <tetramesh/adjacency.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace tetramesh
{
    namespace
    {
        // Both spaces meshed.
        tet_mesh two_regions()
        {
            static const test::mesh hb = test::hollow_box_mesh();
            static const std::vector<region_seed> seeds{ { { 0.5, 0.5, 0.5 }, 7 }, { { 1.5, 1.5, 1.5 }, -3 } };
            generate_options o;
            o.region_seeds = seeds;
            o.refinement.enabled = true;
            o.refinement.size.global_size = 0.6;
            auto r = generate( hb.view(), o );
            EXPECT_TRUE( r );
            return std::move( r ).value().mesh;
        }

        tet_mesh box_with_segment()
        {
            test::mesh m = test::box_mesh();
            const index_t a = m.add_vertex( 0.2, 0.3, 0.4 ), b = m.add_vertex( 0.7, 0.6, 0.5 );
            m.add_segment( a, b );
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = 0.3;
            auto r = generate( m.view(), o );
            EXPECT_TRUE( r );
            return std::move( r ).value().mesh;
        }

        // As lines.
        std::map<std::string, std::vector<std::string>> sections( const std::string& text )
        {
            std::map<std::string, std::vector<std::string>> out;
            std::istringstream in( text );
            std::string line, current;
            while ( std::getline( in, line ) )
            {
                if ( line.size() > 1 && line[ 0 ] == '$' )
                {
                    current = line.rfind( "$End", 0 ) == 0 ? "" : line.substr( 1 );
                    continue;
                }
                if ( !current.empty() ) out[ current ].push_back( line );
            }
            return out;
        }
    } // namespace

    TEST( Adjacency, AgreesWithTheMesh )
    {
        for ( const tet_mesh& mesh : { two_regions(), box_with_segment() } )
        {
            const auto r = build_adjacency( mesh );
            ASSERT_TRUE( r );
            const mesh_adjacency& a = *r;
            const std::size_t nv = mesh.coordinates.size() / 3, nt = mesh.tetrahedra.size() / 4;
            const std::size_t ne = a.edges.size() / 2, nf = a.faces.size() / 3;
            // Euler characteristic of a ball.
            EXPECT_EQ( static_cast<long long>( nv ) - static_cast<long long>( ne ) + static_cast<long long>( nf ) -
                           static_cast<long long>( nt ),
                       1 );
            ASSERT_EQ( a.vertex_tetrahedra_offsets.size(), nv + 1 );
            ASSERT_EQ( a.edge_tetrahedra_offsets.size(), ne + 1 );
            ASSERT_EQ( a.tetrahedron_edges.size(), 6 * nt );
            ASSERT_EQ( a.tetrahedron_faces.size(), 4 * nt );
            for ( std::size_t t = 0; t < nt; ++t )
            {
                const index_t* v = &mesh.tetrahedra[ 4 * t ];
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const auto b = a.vertex_tetrahedra.begin() +
                                   static_cast<std::ptrdiff_t>( a.vertex_tetrahedra_offsets[ v[ i ] ] );
                    const auto e = a.vertex_tetrahedra.begin() +
                                   static_cast<std::ptrdiff_t>( a.vertex_tetrahedra_offsets[ v[ i ] + 1 ] );
                    EXPECT_TRUE( std::binary_search( b, e, static_cast<index_t>( t ) ) );
                    const index_t f = a.tetrahedron_faces[ 4 * t + i ];
                    for ( std::size_t k = 0; k < 3; ++k ) EXPECT_NE( a.faces[ 3 * std::size_t{ f } + k ], v[ i ] );
                    const index_t n = mesh.neighbors[ 4 * t + i ];
                    std::array<index_t, 2> expected{ static_cast<index_t>( t ), n };
                    if ( n != invalid_index && n < t ) std::swap( expected[ 0 ], expected[ 1 ] );
                    EXPECT_EQ( a.face_tetrahedra[ 2 * std::size_t{ f } ], expected[ 0 ] );
                    EXPECT_EQ( a.face_tetrahedra[ 2 * std::size_t{ f } + 1 ], expected[ 1 ] );
                }
                static constexpr int local[ 6 ][ 2 ] = { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 1, 2 }, { 1, 3 }, { 2, 3 } };
                for ( std::size_t k = 0; k < 6; ++k )
                {
                    const index_t ed = a.tetrahedron_edges[ 6 * t + k ];
                    const auto x = std::minmax( v[ local[ k ][ 0 ] ], v[ local[ k ][ 1 ] ] );
                    EXPECT_EQ( a.edges[ 2 * std::size_t{ ed } ], x.first );
                    EXPECT_EQ( a.edges[ 2 * std::size_t{ ed } + 1 ], x.second );
                    const auto b =
                        a.edge_tetrahedra.begin() + static_cast<std::ptrdiff_t>( a.edge_tetrahedra_offsets[ ed ] );
                    const auto e =
                        a.edge_tetrahedra.begin() + static_cast<std::ptrdiff_t>( a.edge_tetrahedra_offsets[ ed + 1 ] );
                    EXPECT_TRUE( std::binary_search( b, e, static_cast<index_t>( t ) ) );
                }
            }
            EXPECT_EQ( a.vertex_tetrahedra.size(), 4 * nt );
            EXPECT_EQ( a.edge_tetrahedra.size(), 6 * nt );
            for ( std::size_t e = 1; e < ne; ++e )
                EXPECT_LT( std::make_pair( a.edges[ 2 * e - 2 ], a.edges[ 2 * e - 1 ] ),
                           std::make_pair( a.edges[ 2 * e ], a.edges[ 2 * e + 1 ] ) );
        }
    }

    TEST( Adjacency, RejectsABadVertexId )
    {
        tet_mesh m;
        m.coordinates = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        m.tetrahedra = { 0, 1, 2, 4 };
        const auto r = build_adjacency( m );
        ASSERT_FALSE( r );
        EXPECT_EQ( r.error().code, error_code::invalid_input );
    }

    TEST( Msh, WritesTheMeshWithPhysicalGroups )
    {
        for ( const tet_mesh& mesh : { two_regions(), box_with_segment() } )
        {
            std::ostringstream out;
            io::write_msh( mesh, out );
            auto s = sections( out.str() );
            ASSERT_EQ( s[ "MeshFormat" ].size(), 1u );
            EXPECT_EQ( s[ "MeshFormat" ][ 0 ], "4.1 0 8" );

            std::set<std::int32_t> regions( mesh.tetrahedron_regions.begin(), mesh.tetrahedron_regions.end() );
            std::set<std::int32_t> surfaces( mesh.boundary_triangle_surface_ids.begin(),
                                             mesh.boundary_triangle_surface_ids.end() );
            const bool segments = !mesh.segment_edges.empty();
            ASSERT_FALSE( s[ "PhysicalNames" ].empty() );
            EXPECT_EQ( std::stoul( s[ "PhysicalNames" ][ 0 ] ),
                       regions.size() + surfaces.size() + ( segments ? 1 : 0 ) );
            for ( const std::int32_t id : regions )
            {
                const std::string name = "\"region " + std::to_string( id ) + "\"";
                EXPECT_TRUE( std::any_of( s[ "PhysicalNames" ].begin(), s[ "PhysicalNames" ].end(),
                                          [ & ]( const std::string& l )
                                          {
                                              return l.rfind( "3 ", 0 ) == 0 && l.find( name ) != std::string::npos;
                                          } ) )
                    << name;
            }

            const std::size_t nv = mesh.coordinates.size() / 3;
            const auto& nodes = s[ "Nodes" ];
            ASSERT_EQ( nodes.size(), 2 + 2 * nv );
            EXPECT_EQ( nodes[ 0 ], "1 " + std::to_string( nv ) + " 1 " + std::to_string( nv ) );
            for ( std::size_t v = 0; v < nv; ++v )
            {
                EXPECT_EQ( std::stoul( nodes[ 2 + v ] ), v + 1 );
                std::istringstream line( nodes[ 2 + nv + v ] );
                double x, y, z;
                line >> x >> y >> z;
                EXPECT_EQ( x, mesh.coordinates[ 3 * v ] );
                EXPECT_EQ( y, mesh.coordinates[ 3 * v + 1 ] );
                EXPECT_EQ( z, mesh.coordinates[ 3 * v + 2 ] );
            }

            std::set<std::array<index_t, 3>> faces;
            for ( std::size_t b = 0; 3 * b < mesh.boundary_triangles.size(); ++b )
            {
                std::array<index_t, 3> f{ mesh.boundary_triangles[ 3 * b ], mesh.boundary_triangles[ 3 * b + 1 ],
                                          mesh.boundary_triangles[ 3 * b + 2 ] };
                std::sort( f.begin(), f.end() );
                faces.insert( f );
            }
            const std::size_t nt = mesh.tetrahedra.size() / 4, ns = mesh.segment_edges.size() / 2;
            const auto& el = s[ "Elements" ];
            ASSERT_FALSE( el.empty() );
            std::istringstream head( el[ 0 ] );
            std::size_t blocks = 0, total = 0;
            head >> blocks >> total;
            EXPECT_EQ( total, nt + faces.size() + ns );
            std::multiset<std::vector<index_t>> written_tets, mesh_tets;
            for ( std::size_t t = 0; t < nt; ++t )
                mesh_tets.insert( { mesh.tetrahedra[ 4 * t ] + 1, mesh.tetrahedra[ 4 * t + 1 ] + 1,
                                    mesh.tetrahedra[ 4 * t + 2 ] + 1, mesh.tetrahedra[ 4 * t + 3 ] + 1 } );
            std::size_t line_no = 1, tag = 1;
            for ( std::size_t b = 0; b < blocks; ++b )
            {
                std::istringstream bh( el[ line_no++ ] );
                int dim = 0, type = 0;
                std::size_t entity = 0, n = 0;
                bh >> dim >> entity >> type >> n;
                EXPECT_EQ( type, dim == 3 ? 4 : dim == 2 ? 2 : 1 );
                for ( std::size_t e = 0; e < n; ++e )
                {
                    std::istringstream l( el[ line_no++ ] );
                    std::size_t t = 0;
                    l >> t;
                    EXPECT_EQ( t, tag++ );
                    std::vector<index_t> v;
                    index_t x;
                    while ( l >> x ) v.push_back( x );
                    if ( dim == 3 ) written_tets.insert( v );
                }
            }
            EXPECT_EQ( written_tets, mesh_tets ); // also in the same order
        }
    }
} // namespace tetramesh
