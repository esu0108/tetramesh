#include "tetramesh/validation/retriangulation_check.hpp"

#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/equal_run.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/surface/coplanar.hpp"

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::validation
{
    using geometry::point_store;
    using geometry::sign;

    namespace
    {
        // Per group of the input.
        struct input_groups
        {
            std::vector<index_t> ref;                   ///< its first triangle
            std::vector<int> axis;                      ///< to drop in the projection; < 0: degenerate
            std::vector<sign> orient;                   ///< of the first triangle in the projection
            std::vector<std::size_t> count;             ///< of its triangles
            std::vector<std::vector<index_t>> vertices; ///< sorted
        };

        input_groups describe_groups( const point_store& s, std::span<const index_t> triangles,
                                      const std::vector<index_t>& group_of, std::size_t groups )
        {
            input_groups ig{ std::vector<index_t>( groups, invalid_index ), std::vector<int>( groups, -1 ),
                             std::vector<sign>( groups, sign::zero ), std::vector<std::size_t>( groups, 0 ),
                             std::vector<std::vector<index_t>>( groups ) };
            for ( std::size_t t = 0; t < group_of.size(); ++t )
            {
                const index_t g = group_of[ t ];
                const index_t* tri = &triangles[ 3 * t ];
                if ( ig.ref[ g ] == invalid_index )
                {
                    ig.ref[ g ] = static_cast<index_t>( t );
                    ig.axis[ g ] = geometry::projection_axis( s, tri[ 0 ], tri[ 1 ], tri[ 2 ] );
                    ig.orient[ g ] = ig.axis[ g ] < 0
                                         ? sign::zero
                                         : geometry::orient2d_dropped( s, tri[ 0 ], tri[ 1 ], tri[ 2 ], ig.axis[ g ] );
                }
                ++ig.count[ g ];
                ig.vertices[ g ].insert( ig.vertices[ g ].end(), tri, tri + 3 );
            }
            for ( auto& v : ig.vertices )
            {
                std::sort( v.begin(), v.end() );
                v.erase( std::unique( v.begin(), v.end() ), v.end() );
            }
            return ig;
        }

        // Each triangle must have the plane, vertices and orientation of its group in the input, and
        // each group as many triangles as there.
        std::optional<retriangulation_issue> check_triangles( const tet_mesh& mesh, const surface_mesh_view& input,
                                                              const point_store& s, input_groups ig )
        {
            std::vector<std::size_t>& left = ig.count;
            for ( std::size_t t = 0; t < mesh.surface_triangle_groups.size(); ++t )
            {
                const index_t g = mesh.surface_triangle_groups[ t ];
                const index_t* tri = &mesh.surface_triangles[ 3 * t ];
                const auto id = static_cast<index_t>( t );
                if ( g >= left.size() || left[ g ] == 0 )
                    return retriangulation_issue{ id, "group out of range or over-full" };
                --left[ g ];
                const index_t* r = &input.triangles[ 3 * std::size_t{ ig.ref[ g ] } ];
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    if ( !std::binary_search( ig.vertices[ g ].begin(), ig.vertices[ g ].end(), tri[ k ] ) ||
                         geometry::orient3d( s, r[ 0 ], r[ 1 ], r[ 2 ], tri[ k ] ) != sign::zero )
                        return retriangulation_issue{ id, "vertex not in its group's plane / vertex set" };
                }
                if ( ig.axis[ g ] < 0 ||
                     geometry::orient2d_dropped( s, tri[ 0 ], tri[ 1 ], tri[ 2 ], ig.axis[ g ] ) != ig.orient[ g ] ||
                     ig.orient[ g ] == sign::zero )
                    return retriangulation_issue{ id, "degenerate or reversed triangle" };
            }
            return std::nullopt;
        }

        // The directed edges of both must cancel in each group.
        std::optional<retriangulation_issue> check_outlines( const tet_mesh& mesh, const surface_mesh_view& input,
                                                             unsigned threads )
        {
            struct edge_use
            {
                index_t group;
                std::uint64_t edge;
                int weight;
                auto operator<=>( const edge_use& ) const = default;
            };
            std::vector<edge_use> uses;
            uses.reserve( input.triangles.size() + mesh.surface_triangles.size() );
            const auto add = [ & ]( std::span<const index_t> triangles, std::span<const index_t> groups, int weight )
            {
                for ( std::size_t e = 0; e < triangles.size(); ++e )
                {
                    const index_t a = triangles[ e ], b = triangles[ e % 3 == 2 ? e - 2 : e + 1 ];
                    uses.push_back( { groups[ e / 3 ], support::edge_key( a, b ), a < b ? weight : -weight } );
                }
            };
            add( input.triangles, mesh.input_triangle_groups, 1 );
            add( mesh.surface_triangles, mesh.surface_triangle_groups, -1 );
            support::parallel_sort( uses, std::less<>(), threads );
            const auto edge_in_group = []( const edge_use& u )
            {
                return std::pair( u.group, u.edge );
            };
            for ( std::size_t i = 0; i < uses.size(); )
            {
                const auto same = support::equal_run( std::span<const edge_use>( uses ), i, edge_in_group );
                int sum = 0;
                for ( const edge_use& u : same ) sum += u.weight;
                if ( sum != 0 )
                    return retriangulation_issue{ same.front().group, "a group's outline differs from the input" };
                i += same.size();
            }
            return std::nullopt;
        }
    } // namespace

    std::optional<retriangulation_issue> check_retriangulation( const tet_mesh& mesh, const surface_mesh_view& input,
                                                                const point_store& points, unsigned threads )
    {
        std::size_t groups = 0;
        const auto expected = surface::coplanar_groups( points, input.triangles, input.surface_ids, groups );
        if ( expected != mesh.input_triangle_groups )
            return retriangulation_issue{ invalid_index, "coplanar groups of the input are wrong" };
        if ( const auto issue =
                 check_triangles( mesh, input, points, describe_groups( points, input.triangles, expected, groups ) ) )
            return issue;
        return check_outlines( mesh, input, threads );
    }
} // namespace tetramesh::validation
