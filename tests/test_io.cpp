#include <tetramesh/io.hpp>
#include <tetramesh/validation.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::io
{
    namespace
    {
        const std::vector<double> tet_coordinates = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        const std::vector<index_t> tet_triangles = { 0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3 };

        result<surface_mesh> parse( result<surface_mesh> ( *reader )( std::istream& ), const std::string& text )
        {
            std::istringstream in( text );
            return reader( in );
        }

        void expect_tetrahedron( const result<surface_mesh>& r )
        {
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r.value().coordinates, tet_coordinates );
            EXPECT_EQ( r.value().triangles, tet_triangles );
            EXPECT_TRUE( validate_surface( r.value().view() ).value().is_valid() );
        }

        TEST( Io, ObjTetrahedronWithReferencesAndComments )
        {
            expect_tetrahedron( parse( read_obj, "# comment\n"
                                                 "v 0 0 0\nv 1 0 0\nv 0 1 0 1.0\nv 0 0 1\n"
                                                 "vt 0 0\nvn 0 0 1\n"
                                                 "f 1/1 3/1 2/1\r\n"
                                                 "f 1//1 2//1 4//1\n"
                                                 "f -4 -1 -2 # relative\n"
                                                 "f 2/1/1 3/1/1 4/1/1\n" ) );
        }

        TEST( Io, ObjPolygonsGroupsLinesAndIgnoredElements )
        {
            const auto r = parse( read_obj, "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\n"
                                            "f 1 4 3 2\n" // a quadrilateral in the unnamed group
                                            "g side\nf 1 2 5\nl 1 2\n"
                                            "o top\nf 2 3 5\ng side\nf 3 4 5\np 1\nl 5/1 -5 3\n" );
            ASSERT_TRUE( r ) << r.error().message;
            const auto& m = r.value();
            EXPECT_EQ( m.triangles, ( std::vector<index_t>{ 0, 3, 2, 0, 2, 1, 0, 1, 4, 1, 2, 4, 2, 3, 4 } ) );
            EXPECT_EQ( m.surface_ids, ( std::vector<std::int32_t>{ 0, 0, 1, 2, 1 } ) );
            EXPECT_EQ( m.info.triangulated_polygons, 1u );
            EXPECT_EQ( m.info.ignored_elements, 1u ); // the point
            EXPECT_EQ( m.segments, ( std::vector<index_t>{ 0, 1, 4, 0, 0, 2 } ) );
            const auto plain = parse( read_obj, "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n" );
            ASSERT_TRUE( plain );
            EXPECT_TRUE( plain.value().surface_ids.empty() );
        }

        TEST( Io, ObjErrorsNameTheLine )
        {
            auto message = []( const std::string& text )
            {
                const auto r = parse( read_obj, text );
                return r ? std::string() : r.error().message;
            };
            EXPECT_NE( message( "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 4\n" ).find( "line 4" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 0\n" ).find( "line 4" ), std::string::npos );
            EXPECT_NE( message( "v 0 0\n" ).find( "line 1" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 x\n" ).find( "not a number" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 0 2\n" ).find( "w != 1" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 0\nv 1 0 0\nl 1\n" ).find( "line 3" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 0\nv 1 0 0\nl 1 3\n" ).find( "bad vertex reference" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 0\nv 1 0 0\nf 1 2\n" ).find( "three corners" ), std::string::npos );
            EXPECT_NE( message( "v 0 0 1e999\n" ).find( "not a number" ), std::string::npos );
        }

        const char* stl_ascii_tet = "solid tet\n"
                                    "facet normal 0 0 -1\n outer loop\n  vertex 0 0 0\n  vertex 0 1 0\n  vertex 1 0 0\n"
                                    " endloop\nendfacet\n"
                                    "facet normal 0 -1 0\n outer loop\n  vertex 0 0 0\n  vertex 1 0 0\n  vertex 0 0 1\n"
                                    " endloop\nendfacet\n"
                                    "facet normal -1 0 0\n outer loop\n  vertex 0 0 0\n  vertex 0 0 1\n  vertex 0 1 0\n"
                                    " endloop\nendfacet\n"
                                    "facet normal 1 1 1\n outer loop\n  vertex 1 0 0\n  vertex 0 1 0\n  vertex 0 0 1\n"
                                    " endloop\nendfacet\n"
                                    "endsolid tet\n";

        TEST( Io, StlAsciiMergesEqualCorners )
        {
            const auto r = parse( read_stl, stl_ascii_tet );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r.value().coordinates, ( std::vector<double>{ 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1 } ) );
            EXPECT_EQ( r.value().triangles.size(), 12u );
            EXPECT_EQ( r.value().info.merged_vertices, 8u );
            EXPECT_TRUE( r.value().surface_ids.empty() );
            EXPECT_TRUE( validate_surface( r.value().view() ).value().is_valid() );
        }

        TEST( Io, StlAsciiSeveralSolidsGiveSurfaceIds )
        {
            const auto r = parse( read_stl, std::string( stl_ascii_tet ) + stl_ascii_tet );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r.value().surface_ids, ( std::vector<std::int32_t>{ 0, 0, 0, 0, 1, 1, 1, 1 } ) );
            const auto bad = parse( read_stl, "solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\n"
                                              "endloop\nendfacet\nendsolid\n" );
            ASSERT_FALSE( bad );
            EXPECT_NE( bad.error().message.find( "line 6" ), std::string::npos );
        }

        std::string binary_stl( const std::vector<std::array<float, 9>>& facets, const std::string& header )
        {
            std::string s = header;
            s.resize( 80, ' ' );
            auto put32 = [ &s ]( std::uint32_t u )
            {
                for ( int k = 0; k < 4; ++k ) s.push_back( static_cast<char>( ( u >> ( 8 * k ) ) & 0xff ) );
            };
            put32( static_cast<std::uint32_t>( facets.size() ) );
            for ( const auto& f : facets )
            {
                for ( int k = 0; k < 3; ++k ) put32( 0 ); // normal
                for ( float x : f ) put32( std::bit_cast<std::uint32_t>( x ) );
                s.push_back( 0 );
                s.push_back( 0 );
            }
            return s;
        }

        TEST( Io, StlBinaryEvenWithASolidHeader )
        {
            const std::vector<std::array<float, 9>> facets = { { 0, 0, 0, 0, 1, 0, 1, 0, 0 },
                                                               { -0.0f, 0, 0, 1, 0, 0, 0, 0, 1 },
                                                               { 0, 0, 0, 0, 0, 1, 0, 1, 0 },
                                                               { 1, 0, 0, 0, 1, 0, 0, 0, 1 } };
            const auto r = parse( read_stl, binary_stl( facets, "solid looks like ASCII" ) );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r.value().coordinates.size(), 12u ); // -0 merged with 0
            EXPECT_EQ( r.value().info.merged_vertices, 8u );
            EXPECT_TRUE( validate_surface( r.value().view() ).value().is_valid() );
            const auto r2 = parse( read_stl, binary_stl( { { 0.1f, 0, 0, 0, 1, 0, 1, 0, 0 } }, "bin" ) );
            ASSERT_TRUE( r2 );
            EXPECT_EQ( r2.value().coordinates[ 0 ], static_cast<double>( 0.1f ) );
            // Neither ASCII nor binary.
            auto cut = binary_stl( facets, "bin" );
            cut.pop_back();
            EXPECT_FALSE( parse( read_stl, cut ) );
        }

        TEST( Io, PlyAsciiWithExtraPropertiesAndElements )
        {
            const auto r = parse( read_ply, "ply\nformat ascii 1.0\ncomment made by hand\n"
                                            "element vertex 4\nproperty float x\nproperty float y\nproperty float z\n"
                                            "property uchar red\n"
                                            "element face 3\nproperty list uchar int vertex_indices\nproperty float q\n"
                                            "element edge 1\nproperty int vertex1\nproperty int vertex2\n"
                                            "end_header\n"
                                            "0 0 0 255\n1 0 0 0\n0 1 0 0\n0 0 1 0\n"
                                            "3 0 2 1 0.5\n3 0 1 3 0.5\n4 0 3 2 1 0.5\n"
                                            "0 1\n" );
            ASSERT_TRUE( r ) << r.error().message;
            EXPECT_EQ( r.value().coordinates, tet_coordinates );
            EXPECT_EQ( r.value().triangles, ( std::vector<index_t>{ 0, 2, 1, 0, 1, 3, 0, 3, 2, 0, 2,
                                                                    1 } ) ); // the last face is a quadrilateral
            EXPECT_EQ( r.value().info.triangulated_polygons, 1u );
        }

        std::string binary_ply( bool big )
        {
            std::string s = std::string( "ply\nformat " ) + ( big ? "binary_big_endian" : "binary_little_endian" ) +
                            " 1.0\nelement vertex 4\nproperty double x\nproperty double y\nproperty double z\n"
                            "property float nx\n"
                            "element face 4\nproperty list uchar uint vertex_indices\nend_header\n";
            auto put = [ & ]( const void* p, std::size_t n )
            {
                unsigned char b[ 8 ];
                std::memcpy( b, p, n );
                if ( big != ( std::endian::native == std::endian::big ) ) std::reverse( b, b + n );
                s.append( reinterpret_cast<const char*>( b ), n );
            };
            for ( std::size_t i = 0; i < 4; ++i )
            {
                for ( int k = 0; k < 3; ++k ) put( &tet_coordinates[ 3 * i + static_cast<std::size_t>( k ) ], 8 );
                const float n = 0;
                put( &n, 4 );
            }
            for ( std::size_t f = 0; f < 4; ++f )
            {
                s.push_back( 3 );
                for ( int k = 0; k < 3; ++k )
                {
                    const std::uint32_t v = tet_triangles[ 3 * f + static_cast<std::size_t>( k ) ];
                    put( &v, 4 );
                }
            }
            return s;
        }

        TEST( Io, PlyBinaryBothByteOrders )
        {
            expect_tetrahedron( parse( read_ply, binary_ply( false ) ) );
            expect_tetrahedron( parse( read_ply, binary_ply( true ) ) );
            auto cut = binary_ply( false );
            cut.resize( cut.size() - 2 );
            const auto r = parse( read_ply, cut );
            ASSERT_FALSE( r );
            EXPECT_NE( r.error().message.find( "byte" ), std::string::npos );
        }

        TEST( Io, PlyBinaryReadsEveryType )
        {
            const auto expect_x = []<class T>( const std::string& type, T value )
            {
                for ( const std::endian order : { std::endian::little, std::endian::big } )
                {
                    const bool big = order == std::endian::big;
                    std::array<char, sizeof( T )> bytes = std::bit_cast<std::array<char, sizeof( T )>>( value );
                    if ( order != std::endian::native ) std::reverse( bytes.begin(), bytes.end() );
                    const std::string s = std::string( "ply\nformat " ) +
                                          ( big ? "binary_big_endian" : "binary_little_endian" ) +
                                          " 1.0\nelement vertex 1\nproperty " + type +
                                          " x\nproperty uchar y\nproperty uchar z\nend_header\n" +
                                          std::string( bytes.begin(), bytes.end() ) + "\x07\x09";
                    const auto r = parse( read_ply, s );
                    ASSERT_TRUE( r ) << type << ": " << r.error().message;
                    EXPECT_EQ( r->coordinates, ( std::vector<double>{ static_cast<double>( value ), 7, 9 } ) ) << type;
                }
            };
            expect_x( "char", std::int8_t{ -100 } );
            expect_x( "uchar", std::uint8_t{ 200 } );
            expect_x( "short", std::int16_t{ -30000 } );
            expect_x( "ushort", std::uint16_t{ 60001 } );
            expect_x( "int", std::int32_t{ -2000000001 } );
            expect_x( "uint", std::uint32_t{ 4000000001u } );
            expect_x( "float", 1.1f );
            expect_x( "double", 1.1 );
        }

        TEST( Io, OffAndErrors )
        {
            expect_tetrahedron( parse( read_off, "OFF\n# tetrahedron\n4 4 6\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n"
                                                 "3 0 2 1\n3 0 1 3 255 0 0\n3 0 3 2\n3 1 2 3\n" ) );
            EXPECT_FALSE( parse( read_off, "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 3\n" ) );
            EXPECT_FALSE( parse( read_off, "COFF\n" ) );
            EXPECT_FALSE(
                parse( read_ply, "ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\nend_header\n0\n" ) );
        }

        TEST( Io, ReadSurfaceChoosesTheFormatByExtension )
        {
            const auto dir = std::filesystem::temp_directory_path() / "tetramesh_test_io";
            std::filesystem::create_directories( dir );
            {
                std::ofstream( dir / "a.OBJ" )
                    << "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 1 4 3\nf 2 3 4\n";
                std::ofstream( dir / "a.stl", std::ios::binary ) << stl_ascii_tet;
                std::ofstream( dir / "a.ply", std::ios::binary ) << binary_ply( false );
                std::ofstream( dir / "a.txt" ) << "x";
            }
            expect_tetrahedron( read_surface( dir / "a.OBJ" ) );
            expect_tetrahedron( read_surface( dir / "a.ply" ) );
            EXPECT_TRUE( read_surface( dir / "a.stl" ) );
            EXPECT_FALSE( read_surface( dir / "a.txt" ) );
            EXPECT_FALSE( read_surface( dir / "missing.obj" ) );
            std::filesystem::remove_all( dir );
        }

        // An error or a mesh, never a crash.
        TEST( Io, CorruptedInputsDoNotCrash )
        {
            const std::string obj =
                "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\ng a\nf 1 3 2\nf 1/1 2/2 4/3\nf -4 -1 -2\nf 2 3 4\n";
            const std::string off = "OFF\n4 4 6\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n";
            const std::vector<std::pair<result<surface_mesh> ( * )( std::istream& ), std::string>> inputs = {
                { read_obj, obj },
                { read_stl, stl_ascii_tet },
                { read_stl, binary_stl( { { 0, 0, 0, 0, 1, 0, 1, 0, 0 }, { 0, 0, 0, 1, 0, 0, 0, 0, 1 } }, "solid" ) },
                { read_ply, binary_ply( false ) },
                { read_ply, binary_ply( true ) },
                { read_off, off } };
            std::uint64_t state = 12345;
            auto next = [ &state ]()
            {
                state = state * 6364136223846793005ull + 1442695040888963407ull;
                return state >> 33;
            };
            const char replacements[] = { '0', '9', '-', ' ', '\n', '/', '\0', '\xff', 'e', '.', '3' };
            int read_ok = 0, rejected = 0;
            for ( const auto& [ reader, text ] : inputs )
            {
                for ( int it = 0; it < 400; ++it )
                {
                    std::string s = text;
                    const int changes = 1 + static_cast<int>( next() % 4 );
                    for ( int k = 0; k < changes; ++k )
                    {
                        const std::size_t at = next() % s.size();
                        if ( next() % 2 )
                            s[ at ] = replacements[ next() % sizeof( replacements ) ];
                        else
                            s[ at ] = static_cast<char>( next() & 0xff );
                    }
                    if ( next() % 5 == 0 ) s.resize( next() % s.size() );
                    std::istringstream in( s );
                    const auto r = reader( in );
                    if ( r )
                    {
                        ++read_ok;
                        const auto& m = r.value();
                        for ( index_t v : m.triangles ) ASSERT_LT( v, m.coordinates.size() / 3 );
                        ASSERT_TRUE( m.surface_ids.empty() || m.surface_ids.size() == m.triangles.size() / 3 );
                    }
                    else
                    {
                        ++rejected;
                    }
                }
            }
            EXPECT_GT( read_ok, 100 );
            EXPECT_GT( rejected, 100 );
        }
    } // namespace
} // namespace tetramesh::io
