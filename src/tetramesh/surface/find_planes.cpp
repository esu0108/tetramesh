#include "tetramesh/surface/find_planes.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/mesh_maps.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <utility>
#include <vector>

namespace tetramesh::surface
{
    namespace
    {
        using geometry::add;
        using geometry::cross;
        using geometry::dot;
        using geometry::length;
        using geometry::point3d;
        using geometry::scale;
        using geometry::sub;

        struct plane
        {
            point3d origin;
            point3d normal; // unit length
        };

        // Triangles and their average plane.
        struct plane_group
        {
            plane fitted;
            std::vector<index_t> triangles;
            double deviation = 0;       // the largest distance of a triangle from the plane
            double total_deviation = 0; // the sum of the distances
        };

        class plane_finder
        {
        public:
            plane_finder( const geometry::point_store& store, std::span<const index_t> triangles,
                          double merge_distance )
                : m_store( store ), m_triangles( triangles ), m_merge_distance( merge_distance )
            {
                prepare();
            }

            // Those with several triangles.
            std::vector<geometry::common_plane> run();

        private:
            void prepare();
            // Gives every triangle a group, except those without a normal that no other one takes. The
            // number of groups.
            std::size_t find_groups();
            // The groups as they are now, with their planes.
            [[nodiscard]] std::vector<plane_group> fit_groups( std::size_t count ) const;
            // Moves each triangle to the group of a neighbor if it is closer to the plane of that one.
            // The planes stay as they are, and a group can fall apart.
            void move_to_nearest( const std::vector<plane_group>& groups );

            [[nodiscard]] std::uint64_t edge_at( std::size_t e ) const
            {
                return support::edge_key( m_triangles[ e ], m_triangles[ e % 3 == 2 ? e - 2 : e + 1 ] );
            }
            // The largest triangles first: their normals are the most accurate.
            [[nodiscard]] std::vector<index_t> by_area() const;
            // The connected triangles in one plane, from the seed; those that have a plane already
            // are left out.
            std::vector<index_t> find_group( index_t seed, const point3d& normal );
            std::vector<index_t> grow( index_t seed, const plane& p );
            // Calls f for the triangles that share an edge with t.
            template <typename F>
            void for_each_neighbor( index_t t, F&& f ) const
            {
                for ( std::size_t k = 0; k < 3; ++k )
                    for ( index_t e = m_first_at_edge.at( edge_at( 3 * std::size_t{ t } + k ) ); e != invalid_index;
                          e = m_next_at_edge[ e ] )
                        if ( e / 3 != t ) f( e / 3 );
            }
            // The average plane of the triangles.
            [[nodiscard]] plane fit( const std::vector<index_t>& members ) const;
            // Of the farthest corner of the triangle.
            [[nodiscard]] double distance( index_t t, const plane& p ) const;
            [[nodiscard]] std::vector<index_t> vertices_of( const std::vector<index_t>& members ) const;

            const geometry::point_store& m_store;
            std::span<const index_t> m_triangles;
            double m_merge_distance;
            std::vector<point3d> m_areas; // normals as long as twice the area
            // The edges of the triangles, 3 each. The first one of each edge, and the next one of
            // the same edge (invalid_index: none), in the order of the triangles.
            support::edge_hash_map<index_t> m_first_at_edge;
            std::vector<index_t> m_next_at_edge;
            std::vector<index_t> m_group_of; // per triangle; invalid_index: none yet
            std::vector<index_t> m_seen;     // per triangle: the last call of grow() that saw it
            index_t m_call = 0;
        };

        void plane_finder::prepare()
        {
            const std::size_t n = m_triangles.size() / 3;
            m_seen.assign( n, 0 );
            m_group_of.assign( n, invalid_index );
            m_areas.reserve( n );
            m_first_at_edge.reserve( 2 * n );
            for ( std::size_t t = 0; t < n; ++t )
            {
                const index_t* v = &m_triangles[ 3 * t ];
                const point3d& a = m_store.approx( v[ 0 ] );
                m_areas.push_back( geometry::triangle_normal( a, m_store.approx( v[ 1 ] ), m_store.approx( v[ 2 ] ) ) );
            }
            m_next_at_edge.assign( 3 * n, invalid_index );
            for ( std::size_t e = 3 * n; e-- > 0; )
            {
                const auto [ first, fresh ] = m_first_at_edge.emplace( edge_at( e ), static_cast<index_t>( e ) );
                if ( fresh ) continue;
                m_next_at_edge[ e ] = first->second;
                first->second = static_cast<index_t>( e );
            }
        }

        double plane_finder::distance( index_t t, const plane& p ) const
        {
            double farthest = 0;
            for ( const index_t v : m_triangles.subspan( 3 * std::size_t{ t }, 3 ) )
                farthest = std::max( farthest, std::abs( dot( sub( m_store.approx( v ), p.origin ), p.normal ) ) );
            return farthest;
        }

        std::vector<index_t> plane_finder::grow( index_t seed, const plane& p )
        {
            ++m_call;
            std::vector<index_t> members{ seed };
            m_seen[ seed ] = m_call;
            for ( std::size_t i = 0; i < members.size(); ++i )
                for_each_neighbor( members[ i ],
                                   [ & ]( index_t t )
                                   {
                                       if ( m_seen[ t ] == m_call || m_group_of[ t ] != invalid_index ) return;
                                       m_seen[ t ] = m_call;
                                       const bool folded_back = !( dot( m_areas[ t ], p.normal ) > 0 );
                                       if ( !folded_back && distance( t, p ) <= m_merge_distance )
                                           members.push_back( t );
                                   } );
            return members;
        }

        plane plane_finder::fit( const std::vector<index_t>& members ) const
        {
            point3d normal{}, center{};
            double total = 0;
            for ( const index_t t : members )
            {
                normal = add( normal, m_areas[ t ] );
                const double weight = length( m_areas[ t ] ) / 3;
                for ( std::size_t k = 0; k < 3; ++k )
                    center = add( center, scale( m_store.approx( m_triangles[ 3 * std::size_t{ t } + k ] ), weight ) );
                total += 3 * weight;
            }
            return { scale( center, 1 / total ), scale( normal, 1 / length( normal ) ) };
        }

        std::vector<index_t> plane_finder::vertices_of( const std::vector<index_t>& members ) const
        {
            std::vector<index_t> vertices;
            for ( const index_t t : members )
                for ( std::size_t k = 0; k < 3; ++k ) vertices.push_back( m_triangles[ 3 * std::size_t{ t } + k ] );
            std::sort( vertices.begin(), vertices.end() );
            vertices.erase( std::unique( vertices.begin(), vertices.end() ), vertices.end() );
            return vertices;
        }

        std::vector<index_t> plane_finder::by_area() const
        {
            std::vector<index_t> order( m_areas.size() );
            std::iota( order.begin(), order.end(), index_t{ 0 } );
            std::stable_sort( order.begin(), order.end(),
                              [ & ]( index_t a, index_t b )
                              {
                                  return dot( m_areas[ a ], m_areas[ a ] ) > dot( m_areas[ b ], m_areas[ b ] );
                              } );
            return order;
        }

        std::vector<index_t> plane_finder::find_group( index_t seed, const point3d& normal )
        {
            const point3d& corner = m_store.approx( m_triangles[ 3 * std::size_t{ seed } ] );
            std::vector<index_t> members = grow( seed, { corner, normal } );
            // The plane of one triangle is inaccurate far away from it.
            for ( bool larger = members.size() > 1; larger; )
            {
                std::vector<index_t> next = grow( seed, fit( members ) );
                larger = next.size() > members.size();
                if ( larger ) members = std::move( next );
            }
            return members;
        }

        std::vector<geometry::common_plane> plane_finder::run()
        {
            const auto total = []( const std::vector<plane_group>& groups )
            {
                double sum = 0;
                for ( const plane_group& g : groups ) sum += g.total_deviation;
                return sum;
            };
            const std::size_t count = find_groups();
            std::vector<plane_group> best = fit_groups( count );
            // The first group found takes all triangles within the merge distance, also small ones just
            // beyond a fold, and they tilt its plane. So the triangles move and the planes follow. Ends:
            // there are only so many ways to group the triangles, and each one kept is better.
            while ( true )
            {
                move_to_nearest( best );
                std::vector<plane_group> next = fit_groups( count );
                if ( !( total( next ) < total( best ) ) ) break;
                best = std::move( next );
            }
            std::vector<geometry::common_plane> planes;
            for ( plane_group& g : best )
                if ( g.triangles.size() > 1 )
                    planes.push_back( { vertices_of( g.triangles ), g.deviation, std::move( g.triangles ) } );
            return planes;
        }

        std::size_t plane_finder::find_groups()
        {
            index_t count = 0;
            for ( const index_t seed : by_area() )
            {
                const auto normal = geometry::unit_vector( m_areas[ seed ] );
                if ( m_group_of[ seed ] != invalid_index || !normal ) continue;
                for ( const index_t t : find_group( seed, *normal ) ) m_group_of[ t ] = count;
                ++count;
            }
            return count;
        }

        std::vector<plane_group> plane_finder::fit_groups( std::size_t count ) const
        {
            std::vector<plane_group> groups( count );
            for ( index_t t = 0; t < m_group_of.size(); ++t )
                if ( m_group_of[ t ] != invalid_index ) groups[ m_group_of[ t ] ].triangles.push_back( t );
            for ( plane_group& g : groups )
            {
                if ( g.triangles.empty() ) continue;
                g.fitted = fit( g.triangles );
                for ( const index_t t : g.triangles )
                {
                    const double d = distance( t, g.fitted );
                    g.deviation = std::max( g.deviation, d );
                    g.total_deviation += d;
                }
            }
            return groups;
        }

        void plane_finder::move_to_nearest( const std::vector<plane_group>& groups )
        {
            std::vector<index_t> open( m_group_of.size() );
            std::iota( open.begin(), open.end(), index_t{ 0 } );
            // Ends: every move brings a triangle closer to its plane.
            while ( !open.empty() )
            {
                const index_t t = open.back();
                open.pop_back();
                if ( m_group_of[ t ] == invalid_index ) continue;
                double least = distance( t, groups[ m_group_of[ t ] ].fitted );
                bool moved = false;
                for_each_neighbor( t,
                                   [ & ]( index_t other )
                                   {
                                       const index_t g = m_group_of[ other ];
                                       if ( g == invalid_index || g == m_group_of[ t ] ||
                                            !( dot( m_areas[ t ], groups[ g ].fitted.normal ) > 0 ) )
                                           return;
                                       const double d = distance( t, groups[ g ].fitted );
                                       if ( !( d < least ) ) return;
                                       least = d;
                                       m_group_of[ t ] = g;
                                       moved = true;
                                   } );
                if ( moved )
                    for_each_neighbor( t,
                                       [ & ]( index_t other )
                                       {
                                           open.push_back( other );
                                       } );
            }
        }

        // points: at least three that are not collinear.
        bool exactly_coplanar( const geometry::point_store& store, const std::vector<index_t>& points )
        {
            const index_t a = points[ 0 ], b = points[ 1 ];
            const auto c = std::find_if( points.begin() + 2, points.end(),
                                         [ & ]( index_t x )
                                         {
                                             return geometry::projection_axis( store, a, b, x ) >= 0;
                                         } );
            return std::all_of( points.begin() + 2, points.end(),
                                [ & ]( index_t x )
                                {
                                    return geometry::orient3d( store, a, b, *c, x ) == geometry::sign::zero;
                                } );
        }

        // How far the rounding of its coordinates can move a point.
        double rounding_error( const geometry::point_store& store )
        {
            double largest = 0;
            for ( std::size_t v = 0; v < store.input_count(); ++v )
                for ( const double c : store.approx( static_cast<index_t>( v ) ) )
                    largest = std::max( largest, std::abs( c ) );
            return std::numbers::sqrt3 * 0.5 * std::numeric_limits<double>::epsilon() * largest;
        }
    } // namespace

    std::shared_ptr<const geometry::common_planes>
    find_planes( const geometry::point_store& store, std::span<const index_t> triangles, double merge_distance )
    {
        std::vector<geometry::common_plane> planes = plane_finder( store, triangles, merge_distance ).run();
        bool all_exact = true;
        for ( geometry::common_plane& p : planes )
            if ( exactly_coplanar( store, p.points ) )
                p.deviation = 0; // measured up to rounding
            else
                all_exact = false;
        if ( all_exact ) return nullptr;
        return std::make_shared<const geometry::common_planes>( store.input_count(), planes, rounding_error( store ) );
    }

    double to_merge_distance( std::span<const double> coordinates, double coplanar_tolerance )
    {
        geometry::bounding_box box;
        for ( const point3d& p : geometry::to_points( coordinates ) ) box.include( p );
        return coplanar_tolerance * box.extent();
    }

    geometry::point_store points_with_planes( const surface_mesh_view& input, double merge_distance )
    {
        const std::vector<point3d> points = geometry::to_points( input.coordinates );
        geometry::point_store exact( points );
        if ( !( merge_distance > 0 ) ) return exact;
        return geometry::point_store( points, find_planes( exact, input.triangles, merge_distance ) );
    }
} // namespace tetramesh::surface
