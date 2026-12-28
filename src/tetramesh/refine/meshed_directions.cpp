#include "tetramesh/refine/meshed_directions.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double rounding = 1e-6; // an angle

        // Of the plane through the origin and a, b; on the side of c.
        vec normal_toward( const vec& a, const vec& b, const vec& c )
        {
            const vec n = cross( a, b );
            const double l = length( n );
            if ( !( l > 0 ) ) return vec{ 0, 0, 0 };
            return scale( n, ( dot( n, c ) < 0 ? -1.0 : 1.0 ) / l );
        }
    } // namespace

    meshed_directions meshed_directions::at_vertex( const constrained_mesh& mesh, index_t v )
    {
        meshed_directions out( mesh.position( v ) );
        std::vector<index_t> star;
        mesh.tr().star( v, star );
        for ( const index_t t : star )
        {
            if ( !mesh.is_tetrahedron( t ) ) continue;
            const triple f = support::inward_face( mesh.tr().tet( t ).v, support::place_of( mesh.tr().tet( t ).v, v ) );
            out.add( mesh.position( f[ 0 ] ), mesh.position( f[ 1 ] ), mesh.position( f[ 2 ] ) );
        }
        return out;
    }

    void meshed_directions::add( const vec& a, const vec& b, const vec& c )
    {
        const vec u = sub( a, m_from ), v = sub( b, m_from ), w = sub( c, m_from );
        const std::array<vec, 3> normals{ normal_toward( u, v, w ), normal_toward( v, w, u ),
                                          normal_toward( w, u, v ) };
        // A flat tetrahedron has no inside. Its normals would admit every direction in its plane.
        const bool is_flat = !( dot( normals[ 0 ], w ) > rounding * length( w ) &&
                                dot( normals[ 1 ], u ) > rounding * length( u ) &&
                                dot( normals[ 2 ], v ) > rounding * length( v ) );
        if ( !is_flat ) m_cones.push_back( normals );
    }

    bool meshed_directions::contain( const vec& direction ) const
    {
        const double lowest = -rounding * length( direction );
        return std::any_of( m_cones.begin(), m_cones.end(),
                            [ & ]( const std::array<vec, 3>& normals )
                            {
                                return std::all_of( normals.begin(), normals.end(),
                                                    [ & ]( const vec& n )
                                                    {
                                                        return dot( n, direction ) >= lowest;
                                                    } );
                            } );
    }
} // namespace tetramesh::refine
