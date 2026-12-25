#include "tetramesh/combine/interior_points.hpp"

#include "tetramesh/arrangement/connected_faces.hpp"
#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace tetramesh::combine
{
    using geometry::point3d;

    namespace
    {
        constexpr double infinite = std::numeric_limits<double>::infinity();

        class point_finder
        {
        public:
            point_finder( const working_surface& s, const body_spaces& spaces, unsigned threads )
                : m_surface( s ), m_spaces( spaces )
            {
                std::vector<geometry::bounding_box> boxes;
                for ( const triple& t : s.triangles ) boxes.push_back( s.box_of( t ) );
                std::vector<index_t> items( boxes.size() );
                std::iota( items.begin(), items.end(), index_t{ 0 } );
                m_tree = spatial::box_tree( std::move( items ), boxes, threads );
            }

            // In the space next to the triangles, on the side the normals point to if ahead.
            // The triangles are tried in their order.
            [[nodiscard]] std::optional<point3d> find( std::span<const index_t> triangles, bool ahead,
                                                       const region& wanted ) const
            {
                constexpr std::size_t compared = 16;
                std::optional<point3d> best;
                double best_distance2 = 0;
                for ( std::size_t i = 0; i < triangles.size() && ( i < compared || !best ); ++i )
                {
                    const auto p = halfway( triangles[ i ], ahead );
                    if ( !p ) continue;
                    const double d2 = distance2( *p );
                    if ( d2 <= best_distance2 || m_spaces.at( *p ) != wanted ) continue;
                    best = p;
                    best_distance2 = d2;
                }
                return best;
            }

        private:
            [[nodiscard]] geometry::triangle_corners corners( index_t t ) const
            {
                const auto& [ a, b, c ] = m_surface.triangles[ t ];
                return { m_surface.points[ a ], m_surface.points[ b ], m_surface.points[ c ] };
            }

            // Between the center of the triangle and the next one along the normal.
            [[nodiscard]] std::optional<point3d> halfway( index_t t, bool ahead ) const
            {
                const auto [ a, b, c ] = corners( t );
                const auto normal = geometry::unit_vector( geometry::triangle_normal( a, b, c ) );
                if ( !normal ) return std::nullopt;
                const point3d from = geometry::triangle_center( a, b, c );
                const point3d direction = geometry::scale( *normal, ahead ? 1.0 : -1.0 );
                double nearest = infinite;
                m_tree.traverse(
                    [ & ]( const geometry::bounding_box& box )
                    {
                        return enters( from, direction, nearest, box );
                    },
                    [ & ]( index_t other )
                    {
                        if ( other != t ) nearest = std::min( nearest, hit( from, direction, corners( other ) ) );
                        return true;
                    } );
                if ( nearest == infinite ) return std::nullopt;
                return geometry::add( from, geometry::scale( direction, nearest / 2 ) );
            }

            static bool enters( const point3d& from, const point3d& direction, double limit,
                                const geometry::bounding_box& box )
            {
                double first = 0, last = limit;
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    if ( direction[ k ] == 0 )
                    {
                        if ( from[ k ] < box.lo[ k ] || from[ k ] > box.hi[ k ] ) return false;
                        continue;
                    }
                    const double x = ( box.lo[ k ] - from[ k ] ) / direction[ k ];
                    const double y = ( box.hi[ k ] - from[ k ] ) / direction[ k ];
                    first = std::max( first, std::min( x, y ) );
                    last = std::min( last, std::max( x, y ) );
                }
                // The rounding of the divisions.
                return first <= last * ( 1 + 1e-12 );
            }

            // The distance along the ray; infinite without a hit.
            static double hit( const point3d& from, const point3d& direction, const geometry::triangle_corners& t )
            {
                const point3d ab = geometry::sub( t[ 1 ], t[ 0 ] ), ac = geometry::sub( t[ 2 ], t[ 0 ] );
                const point3d n = geometry::cross( direction, ac );
                const double det = geometry::dot( ab, n );
                if ( det == 0 ) return infinite;
                const point3d o = geometry::sub( from, t[ 0 ] );
                const point3d m = geometry::cross( o, ab );
                const double u = geometry::dot( o, n ) / det, v = geometry::dot( direction, m ) / det;
                // Rays through an edge must hit.
                constexpr double rounding = 1e-12;
                if ( u < -rounding || v < -rounding || u + v > 1 + rounding ) return infinite;
                const double along = geometry::dot( ac, m ) / det;
                return along > 0 ? along : infinite;
            }

            [[nodiscard]] double distance2( const point3d& p ) const
            {
                return m_tree
                    .nearest( p, infinite,
                              [ & ]( index_t t )
                              {
                                  const auto [ a, b, c ] = corners( t );
                                  return geometry::triangle_distance2( p, a, b, c );
                              } )
                    .distance2;
            }

            const working_surface& m_surface;
            const body_spaces& m_spaces;
            spatial::box_tree m_tree;
        };
    } // namespace

    std::optional<std::vector<region_seed>> interior_points( const working_surface& s,
                                                             std::span<const side_regions> regions,
                                                             const body_spaces& spaces, unsigned threads )
    {
        const point_finder finder( s, spaces, threads );
        std::vector<region_seed> out;
        const auto parts = connected_faces( s.points, s.triangles,
                                            [ & ]( index_t a, index_t b )
                                            {
                                                return s.sides[ a ] == s.sides[ b ];
                                            } );
        for ( const auto& part : parts )
        {
            const side_regions& of = regions[ s.sides[ part.front() ] ];
            for ( const bool ahead : { false, true } )
            {
                const region& wanted = ahead ? of.ahead : of.behind;
                if ( !wanted ) continue;
                const auto p = finder.find( part, ahead, wanted );
                if ( !p ) return std::nullopt;
                out.push_back( { { ( *p )[ 0 ], ( *p )[ 1 ], ( *p )[ 2 ] }, *wanted } );
            }
        }
        return out;
    }
} // namespace tetramesh::combine
