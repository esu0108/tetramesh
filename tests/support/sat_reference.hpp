#pragma once
// Intersection of small integer triangles and tetrahedra by the separating axis theorem.
// The axes are the face normals, the in-plane edge normals of triangles and the cross
// products of edges.

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace tetramesh::test
{
    using ivec = std::array<std::int64_t, 3>;

    inline ivec isub( const ivec& a, const ivec& b )
    {
        return { a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ], a[ 2 ] - b[ 2 ] };
    }
    inline ivec icross( const ivec& a, const ivec& b )
    {
        return { a[ 1 ] * b[ 2 ] - a[ 2 ] * b[ 1 ], a[ 2 ] * b[ 0 ] - a[ 0 ] * b[ 2 ],
                 a[ 0 ] * b[ 1 ] - a[ 1 ] * b[ 0 ] };
    }
    inline std::int64_t idot( const ivec& a, const ivec& b )
    {
        return a[ 0 ] * b[ 0 ] + a[ 1 ] * b[ 1 ] + a[ 2 ] * b[ 2 ];
    }

    struct ipolytope
    {
        std::vector<ivec> vertices;
        std::vector<std::array<int, 2>> edges;
        std::vector<ivec> facet_normals;
    };

    inline ipolytope triangle_polytope( const ivec& a, const ivec& b, const ivec& c )
    {
        ipolytope p;
        p.vertices = { a, b, c };
        p.edges = { { 0, 1 }, { 1, 2 }, { 2, 0 } };
        const ivec n = icross( isub( b, a ), isub( c, a ) );
        p.facet_normals = { n };
        for ( const auto& e : p.edges )
        {
            p.facet_normals.push_back( icross( n, isub( p.vertices[ static_cast<std::size_t>( e[ 1 ] ) ],
                                                        p.vertices[ static_cast<std::size_t>( e[ 0 ] ) ] ) ) );
        }
        return p;
    }

    inline ipolytope tetra_polytope( const std::array<ivec, 4>& v )
    {
        ipolytope p;
        p.vertices.assign( v.begin(), v.end() );
        p.edges = { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 1, 2 }, { 1, 3 }, { 2, 3 } };
        const int faces[ 4 ][ 3 ] = { { 1, 2, 3 }, { 0, 2, 3 }, { 0, 1, 3 }, { 0, 1, 2 } };
        for ( const auto& f : faces )
        {
            p.facet_normals.push_back(
                icross( isub( v[ static_cast<std::size_t>( f[ 1 ] ) ], v[ static_cast<std::size_t>( f[ 0 ] ) ] ),
                        isub( v[ static_cast<std::size_t>( f[ 2 ] ) ], v[ static_cast<std::size_t>( f[ 0 ] ) ] ) ) );
        }
        return p;
    }

    inline bool separated_along( const ivec& axis, const ipolytope& a, const ipolytope& b )
    {
        if ( axis == ivec{ 0, 0, 0 } ) return false;
        std::int64_t amin = std::numeric_limits<std::int64_t>::max(), amax = std::numeric_limits<std::int64_t>::min();
        std::int64_t bmin = amin, bmax = amax;
        for ( const auto& v : a.vertices )
        {
            amin = std::min( amin, idot( axis, v ) );
            amax = std::max( amax, idot( axis, v ) );
        }
        for ( const auto& v : b.vertices )
        {
            bmin = std::min( bmin, idot( axis, v ) );
            bmax = std::max( bmax, idot( axis, v ) );
        }
        return amax < bmin || bmax < amin;
    }

    inline bool sat_intersect( const ipolytope& a, const ipolytope& b )
    {
        for ( const auto& n : a.facet_normals )
            if ( separated_along( n, a, b ) ) return false;
        for ( const auto& n : b.facet_normals )
            if ( separated_along( n, a, b ) ) return false;
        for ( const auto& ea : a.edges )
        {
            const ivec da = isub( a.vertices[ static_cast<std::size_t>( ea[ 1 ] ) ],
                                  a.vertices[ static_cast<std::size_t>( ea[ 0 ] ) ] );
            for ( const auto& eb : b.edges )
            {
                const ivec db = isub( b.vertices[ static_cast<std::size_t>( eb[ 1 ] ) ],
                                      b.vertices[ static_cast<std::size_t>( eb[ 0 ] ) ] );
                if ( separated_along( icross( da, db ), a, b ) ) return false;
            }
        }
        return true;
    }
} // namespace tetramesh::test
