#pragma once
// Tests in rounded coordinates that decide where to insert, never whether a mesh is
// valid.

#include "tetramesh/geometry/vec3.hpp"

namespace tetramesh::refine
{
    using vec = geometry::point3d;
    using geometry::add;
    using geometry::cross;
    using geometry::dot;
    using geometry::length;
    using geometry::scale;
    using geometry::sub;
    using geometry::tetrahedron_circumcenter;
    using geometry::triangle_circumcenter;

    /// w is inside the ball with the diameter uv.
    inline bool encroaches_segment( const vec& w, const vec& u, const vec& v )
    {
        const vec a = sub( w, u ), b = sub( w, v );
        const vec e = sub( v, u );
        return dot( a, b ) < -1e-12 * dot( e, e );
    }

    /// w is inside the smallest ball through a, b, c.
    inline bool encroaches_triangle( const vec& w, const vec& a, const vec& b, const vec& c )
    {
        const vec cc = triangle_circumcenter( a, b, c );
        const vec r = sub( a, cc );
        const vec d = sub( w, cc );
        return dot( d, d ) < dot( r, r ) * ( 1.0 - 1e-12 );
    }
} // namespace tetramesh::refine
