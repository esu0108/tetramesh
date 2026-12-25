#include "tetramesh/combine/body_spaces.hpp"

#include "tetramesh/arrangement/connected_faces.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <utility>

namespace tetramesh::combine
{
    using geometry::point3d;

    namespace
    {
        // Counting cavities, whatever the orientations of the surfaces are.
        bool is_inside( double winding )
        {
            return std::lround( winding ) % 2 != 0;
        }
    } // namespace

    body_spaces::body_spaces( const working_surface& s, std::span<const region> regions )
        : m_points( s.points ), m_bodies( regions.size() )
    {
        for ( std::size_t b = 0; b < regions.size(); ++b ) m_bodies[ b ].id = regions[ b ];
        std::unordered_map<triple, std::size_t, support::triple_hash> places;
        std::vector<std::vector<index_t>> copies;
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
        {
            const auto [ found, added ] = places.try_emplace( support::sorted( s.triangles[ t ] ), copies.size() );
            if ( added ) copies.emplace_back();
            copies[ found->second ].push_back( static_cast<index_t>( t ) );
        }
        for ( const auto& of_face : copies ) add_face( s, of_face );
        for ( body_surface& b : m_bodies ) b.winding.emplace( m_points, b.triangles, b.weights );
    }

    void body_spaces::add_face( const working_surface& s, const std::vector<index_t>& copies )
    {
        const auto by_body = [ & ]( index_t a, index_t b )
        {
            return s.bodies[ a ] < s.bodies[ b ];
        };
        const index_t last = *std::max_element( copies.begin(), copies.end(), by_body );
        face f{ s.triangles[ last ], last, {} };
        for ( const index_t t : copies )
        {
            const triple& corners = s.triangles[ t ];
            body_surface& body = m_bodies[ s.bodies[ t ] ];
            const bool same = support::oriented_key( corners ) == support::oriented_key( f.corners );
            f.uses.push_back( { s.bodies[ t ], same, body.triangles.size() } );
            body.triangles.push_back( corners );
            body.weights.push_back( 1 );
            body.box.include( s.box_of( corners ) );
        }
        std::sort( f.uses.begin(), f.uses.end(),
                   []( const face::use& a, const face::use& b )
                   {
                       return a.body < b.body;
                   } );
        m_faces.push_back( std::move( f ) );
    }

    region body_spaces::at( const point3d& p ) const
    {
        for ( auto b = m_bodies.rbegin(); b != m_bodies.rend(); ++b )
            if ( b->box.contains( p ) && is_inside( b->winding->at( p ) ) ) return b->id;
        return std::nullopt;
    }

    winding_number::both_sides body_spaces::winding_beside( const face& f, index_t body ) const
    {
        const body_surface& of = m_bodies[ body ];
        const auto use = std::find_if( f.uses.begin(), f.uses.end(),
                                       [ & ]( const face::use& u )
                                       {
                                           return u.body == body;
                                       } );
        if ( use == f.uses.end() )
        {
            const auto& [ a, b, c ] = f.corners;
            const point3d center = geometry::triangle_center( m_points[ a ], m_points[ b ], m_points[ c ] );
            const double winding = of.box.contains( center ) ? of.winding->at( center ) : 0;
            return { winding, winding };
        }
        auto out = of.winding->beside( use->place );
        if ( !use->same_orientation ) std::swap( out.behind, out.ahead );
        return out;
    }

    side_regions body_spaces::sides_of( const face& f ) const
    {
        const body_surface *behind = nullptr, *ahead = nullptr;
        for ( std::size_t b = m_bodies.size(); b-- > 0 && !( behind && ahead ); )
        {
            const auto winding = winding_beside( f, static_cast<index_t>( b ) );
            if ( !behind && is_inside( winding.behind ) ) behind = &m_bodies[ b ];
            if ( !ahead && is_inside( winding.ahead ) ) ahead = &m_bodies[ b ];
        }
        return { behind ? behind->id : std::nullopt, ahead ? ahead->id : std::nullopt };
    }

    std::vector<body_spaces::boundary_triangle> body_spaces::boundary() const
    {
        std::vector<triple> corners;
        for ( const face& f : m_faces ) corners.push_back( f.corners );
        std::vector<boundary_triangle> out;
        const auto parts = connected_faces( m_points, corners,
                                            [ & ]( index_t a, index_t b )
                                            {
                                                return m_faces[ a ].uses == m_faces[ b ].uses;
                                            } );
        for ( const auto& part : parts )
        {
            const side_regions sides = sides_of( m_faces[ part.front() ] );
            if ( sides.behind == sides.ahead ) continue;
            for ( const index_t f : part ) out.push_back( { m_faces[ f ].triangle, sides } );
        }
        std::sort( out.begin(), out.end(),
                   []( const boundary_triangle& a, const boundary_triangle& b )
                   {
                       return a.triangle < b.triangle;
                   } );
        return out;
    }
} // namespace tetramesh::combine
