#pragma once
// Test surfaces: closed and oriented outward.

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include "det_math.hpp"

#include <cmath>
#include <algorithm>
#include <numbers>
#include <random>
#include <vector>

namespace tetramesh::test
{
    struct mesh
    {
        std::vector<double> coords;
        std::vector<index_t> tris;
        std::vector<index_t> segs; ///< constraint segments

        [[nodiscard]] surface_mesh_view view() const { return { coords, tris, {}, segs }; }
        [[nodiscard]] index_t vertex_count() const { return static_cast<index_t>( coords.size() / 3 ); }

        index_t add_vertex( double x, double y, double z )
        {
            const index_t i = vertex_count();
            coords.insert( coords.end(), { x, y, z } );
            return i;
        }
        void add_triangle( index_t a, index_t b, index_t c ) { tris.insert( tris.end(), { a, b, c } ); }
        void add_segment( index_t a, index_t b ) { segs.insert( segs.end(), { a, b } ); }

        /// flip: with the orientation reversed.
        void append( const mesh& m, bool flip = false )
        {
            const index_t off = vertex_count();
            coords.insert( coords.end(), m.coords.begin(), m.coords.end() );
            for ( std::size_t t = 0; t < m.tris.size(); t += 3 )
            {
                if ( flip )
                {
                    add_triangle( m.tris[ t ] + off, m.tris[ t + 2 ] + off, m.tris[ t + 1 ] + off );
                }
                else
                {
                    add_triangle( m.tris[ t ] + off, m.tris[ t + 1 ] + off, m.tris[ t + 2 ] + off );
                }
            }
        }
    };

    inline mesh tetrahedron_mesh()
    {
        mesh m;
        m.add_vertex( 0, 0, 0 );
        m.add_vertex( 1, 0, 0 );
        m.add_vertex( 0, 1, 0 );
        m.add_vertex( 0, 0, 1 );
        m.add_triangle( 0, 2, 1 );
        m.add_triangle( 0, 1, 3 );
        m.add_triangle( 0, 3, 2 );
        m.add_triangle( 1, 2, 3 );
        return m;
    }

    /// Vertex i is at the offset ( i & 1, ( i >> 1 ) & 1, ( i >> 2 ) & 1 ).
    inline mesh box_mesh( double x0 = 0, double y0 = 0, double z0 = 0, double sx = 1, double sy = 1, double sz = 1 )
    {
        mesh m;
        for ( int i = 0; i < 8; ++i )
        {
            m.add_vertex( x0 + sx * ( i & 1 ), y0 + sy * ( ( i >> 1 ) & 1 ), z0 + sz * ( ( i >> 2 ) & 1 ) );
        }
        const index_t t[ 12 ][ 3 ] = { { 0, 2, 3 }, { 0, 3, 1 }, { 4, 5, 7 }, { 4, 7, 6 }, { 0, 1, 5 }, { 0, 5, 4 },
                                       { 2, 6, 7 }, { 2, 7, 3 }, { 0, 4, 6 }, { 0, 6, 2 }, { 1, 3, 7 }, { 1, 7, 5 } };
        for ( const auto& f : t ) m.add_triangle( f[ 0 ], f[ 1 ], f[ 2 ] );
        return m;
    }

    /// rings: without the poles.
    inline mesh uv_sphere_mesh( int rings, int segments, double r = 1.0 )
    {
        mesh m;
        const index_t north = m.add_vertex( 0, 0, r );
        for ( int i = 0; i < rings; ++i )
        {
            const auto [ st, ct ] = sin_cos_turns( 0.5 * ( i + 1 ) / ( rings + 1 ) );
            for ( int j = 0; j < segments; ++j )
            {
                const auto [ sp, cp ] = sin_cos_turns( static_cast<double>( j ) / segments );
                m.add_vertex( r * st * cp, r * st * sp, r * ct );
            }
        }
        const index_t south = m.add_vertex( 0, 0, -r );
        auto v = [ segments ]( int i, int j )
        {
            return static_cast<index_t>( 1 + i * segments + ( j % segments ) );
        };
        for ( int j = 0; j < segments; ++j ) m.add_triangle( north, v( 0, j ), v( 0, j + 1 ) );
        for ( int i = 0; i + 1 < rings; ++i )
        {
            for ( int j = 0; j < segments; ++j )
            {
                m.add_triangle( v( i, j ), v( i + 1, j ), v( i + 1, j + 1 ) );
                m.add_triangle( v( i, j ), v( i + 1, j + 1 ), v( i, j + 1 ) );
            }
        }
        for ( int j = 0; j < segments; ++j ) m.add_triangle( v( rings - 1, j ), south, v( rings - 1, j + 1 ) );
        return m;
    }

    /// A scaled UV sphere.
    inline mesh ellipsoid_mesh( int rings, int segments, double a, double b, double c )
    {
        mesh m = uv_sphere_mesh( rings, segments, 1.0 );
        for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
        {
            m.coords[ i ] *= a;
            m.coords[ i + 1 ] *= b;
            m.coords[ i + 2 ] *= c;
        }
        return m;
    }

    // From z = 0 to h; each cap is a fan.
    inline mesh cylinder_mesh( int segments, double r, double h )
    {
        mesh m;
        for ( int k = 0; k < 2; ++k )
            for ( int j = 0; j < segments; ++j )
            {
                const auto [ sp, cp ] = sin_cos_turns( static_cast<double>( j ) / segments );
                m.add_vertex( r * cp, r * sp, k * h );
            }
        const index_t bottom = m.add_vertex( 0, 0, 0 );
        const index_t top = m.add_vertex( 0, 0, h );
        auto v = [ segments ]( int k, int j )
        {
            return static_cast<index_t>( k * segments + ( j % segments ) );
        };
        for ( int j = 0; j < segments; ++j )
        {
            m.add_triangle( v( 0, j ), v( 0, j + 1 ), v( 1, j + 1 ) );
            m.add_triangle( v( 0, j ), v( 1, j + 1 ), v( 1, j ) );
            m.add_triangle( bottom, v( 0, j + 1 ), v( 0, j ) );
            m.add_triangle( top, v( 1, j ), v( 1, j + 1 ) );
        }
        return m;
    }

    inline mesh hollow_box_mesh()
    {
        mesh m = box_mesh( 0, 0, 0, 3, 3, 3 );
        m.append( box_mesh( 1, 1, 1, 1, 1, 1 ), /*flip=*/true );
        return m;
    }

    inline mesh star_prism_mesh( int points = 5, double r_out = 2.0, double r_in = 0.7, double h = 1.0 )
    {
        mesh m;
        const int n = 2 * points;
        const index_t c0 = m.add_vertex( 0, 0, 0 );
        const index_t c1 = m.add_vertex( 0, 0, h );
        for ( int z = 0; z < 2; ++z )
        {
            for ( int i = 0; i < n; ++i )
            {
                const double r = ( i % 2 == 0 ) ? r_out : r_in;
                const auto [ sa, ca ] = sin_cos_turns( static_cast<double>( i ) / n );
                m.add_vertex( r * ca, r * sa, z * h );
            }
        }
        auto bot = []( int i, int n_ )
        {
            return static_cast<index_t>( 2 + ( i % n_ ) );
        };
        auto top = []( int i, int n_ )
        {
            return static_cast<index_t>( 2 + n_ + ( i % n_ ) );
        };
        for ( int i = 0; i < n; ++i )
        {
            m.add_triangle( c0, bot( i + 1, n ), bot( i, n ) );              // bottom
            m.add_triangle( c1, top( i, n ), top( i + 1, n ) );              // top
            m.add_triangle( bot( i, n ), bot( i + 1, n ), top( i + 1, n ) ); // side
            m.add_triangle( bot( i, n ), top( i + 1, n ), top( i, n ) );
        }
        return m;
    }

    /// Very acute angles at the apex.
    inline mesh needle_cone_mesh( int segments = 24, double radius = 0.2, double height = 10.0 )
    {
        mesh m;
        const index_t apex = m.add_vertex( 0, 0, height );
        const index_t base = m.add_vertex( 0, 0, 0 );
        for ( int i = 0; i < segments; ++i )
        {
            const auto [ sa, ca ] = sin_cos_turns( static_cast<double>( i ) / segments );
            m.add_vertex( radius * ca, radius * sa, 0 );
        }
        auto r = [ segments ]( int i )
        {
            return static_cast<index_t>( 2 + ( i % segments ) );
        };
        for ( int i = 0; i < segments; ++i )
        {
            m.add_triangle( apex, r( i ), r( i + 1 ) );
            m.add_triangle( base, r( i + 1 ), r( i ) );
        }
        return m;
    }

    /// Thin boxes, slightly rotated, with small gaps: many facets have to be recovered.
    inline mesh stacked_slabs_mesh( unsigned seed, int layers )
    {
        std::mt19937_64 rng( seed );
        // std::uniform_real_distribution differs between libraries.
        auto u = [ &rng ]()
        {
            return static_cast<double>( rng() >> 11 ) * 0x1p-53;
        };
        auto snap = []( double x )
        {
            return std::nearbyint( x * 0x1p24 ) * 0x1p-24;
        };
        mesh m;
        double top = 0.0;
        for ( int layer = 0; layer < layers; ++layer )
        {
            const double sx = 0.5 + u(), sy = 0.5 + u(), th = 0.05 + 0.3 * u();
            const double gap = std::pow( 10.0, -1.0 - 2.5 * u() );
            const double ang = u() * 6.283, tilt = ( u() - 0.5 ) * gap * 0.5;
            const double cx = ( u() - 0.5 ) * 0.3, cy = ( u() - 0.5 ) * 0.3;
            mesh b = box_mesh( -sx / 2, -sy / 2, 0, sx, sy, th );
            const double ca = std::cos( ang ), sa = std::sin( ang ), ct = std::cos( tilt ), st = std::sin( tilt );
            double zmin = 1e300;
            for ( std::size_t i = 0; i < b.coords.size(); i += 3 )
            {
                const double x = b.coords[ i ], y = b.coords[ i + 1 ], z = b.coords[ i + 2 ];
                const double y2 = y * ct - z * st, z2 = y * st + z * ct;
                b.coords[ i ] = snap( ca * x - sa * y2 + cx );
                b.coords[ i + 1 ] = snap( sa * x + ca * y2 + cy );
                b.coords[ i + 2 ] = z2;
                zmin = std::min( zmin, z2 );
            }
            const double shift = top + gap - zmin;
            double zmax = -1e300;
            for ( std::size_t i = 2; i < b.coords.size(); i += 3 )
            {
                b.coords[ i ] = snap( b.coords[ i ] + shift );
                zmax = std::max( zmax, b.coords[ i ] );
            }
            top = zmax;
            m.append( b );
        }
        return m;
    }

    // Flat faces are then flat only up to rounding.
    inline mesh tilted( mesh m, bool as_float = false )
    {
        const double c1 = std::cos( 0.5 ), s1 = std::sin( 0.5 ), c2 = std::cos( 0.7 ), s2 = std::sin( 0.7 );
        for ( std::size_t i = 0; i < m.coords.size(); i += 3 )
        {
            const double x = m.coords[ i ], y = m.coords[ i + 1 ], z = m.coords[ i + 2 ];
            const double x1 = c1 * x - s1 * y, y1 = s1 * x + c1 * y;
            m.coords[ i ] = x1;
            m.coords[ i + 1 ] = c2 * y1 - s2 * z;
            m.coords[ i + 2 ] = s2 * y1 + c2 * z;
        }
        if ( as_float )
            for ( double& x : m.coords ) x = static_cast<double>( static_cast<float>( x ) );
        return m;
    }
} // namespace tetramesh::test
