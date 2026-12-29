#pragma once
// What all parts of the refinement share. In a parallel round, each region changes only
// what belongs to it.

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/refine/input_facets.hpp"
#include "tetramesh/refine/protection.hpp"
#include "tetramesh/refine/refiner.hpp"
#include "tetramesh/refine/segment_chains.hpp"
#include "tetramesh/refine/split_floor.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    /// A tetrahedron as it was when queued. Its slot may have been reused since: see
    /// refinement_state::is_current().
    struct queued_tetrahedron
    {
        index_t id;
        tetrahedron_vertices v;
    };

    /// What decides the size of a tetrahedron, also once it is no longer in the mesh.
    struct sized_tetrahedron
    {
        tetrahedron_vertices v;
        std::int32_t region;
    };

    struct refinement_state
    {
        constrained_mesh& mesh;
        const refine_options& options;
        /// Interior points with a smaller id do not encroach on constraints.
        const std::size_t given_points;

        /// The triangles, and each given segment as a triangle ( a, b, b ).
        std::vector<index_t> field_triangles;
        feature_field field; ///< built only if needed
        input_facets facets;
        geometry::bounding_box input_bounds; ///< around the input points
        split_floor floor;
        protection_regions protection;
        vertex_protection protected_vertices;
        segment_chains chains;
        bool size_only = false; ///< is_bad() looks only at the size

        refinement_state( constrained_mesh& working, std::span<const index_t> triangles, const refine_options& opt );
        refinement_state( const refinement_state& ) = delete;
        refinement_state& operator=( const refinement_state& ) = delete;

        /// Builds the chains from the points that already lie on the segments.
        [[nodiscard]] result<void> init_chains();
        /// Computes the floors and the protection regions.
        void init_limits( std::span<const index_t> triangles );
        /// Removes unused point ids. Returns the new id of each point.
        std::vector<index_t> compact();

        [[nodiscard]] vec circumcenter( const tetrahedron_vertices& v ) const
        {
            return tetrahedron_circumcenter( mesh.position( v[ 0 ] ), mesh.position( v[ 1 ] ), mesh.position( v[ 2 ] ),
                                             mesh.position( v[ 3 ] ) );
        }
        [[nodiscard]] vec circumcenter( const triple& f ) const
        {
            return triangle_circumcenter( mesh.position( f[ 0 ] ), mesh.position( f[ 1 ] ), mesh.position( f[ 2 ] ) );
        }
        [[nodiscard]] double circumradius( const triple& f ) const
        {
            return length( sub( mesh.position( f[ 0 ] ), circumcenter( f ) ) );
        }
        [[nodiscard]] double edge_length( std::uint64_t k ) const
        {
            const auto [ u, v ] = edge_vertices( k );
            return length( sub( mesh.position( u ), mesh.position( v ) ) );
        }
        [[nodiscard]] double shortest_edge( const tetrahedron_vertices& v ) const;
        /// The first one if several are equally long.
        [[nodiscard]] std::array<index_t, 2> longest_edge( const tetrahedron_vertices& v ) const;

        /// Whether q is still in the mesh.
        [[nodiscard]] bool is_current( const queued_tetrahedron& q ) const
        {
            return mesh.is_tetrahedron( q.id ) && mesh.tr().tet( q.id ).v == q.v;
        }
        [[nodiscard]] sized_tetrahedron sized( index_t t ) const
        {
            return { mesh.tr().tet( t ).v, mesh.region_of( t ) };
        }
        /// The longest edge allowed for a tetrahedron.
        [[nodiscard]] double size_of( const sized_tetrahedron& t ) const;
        /// Whether the longest edge is above size_of().
        [[nodiscard]] bool too_large( index_t t ) const;
        /// Why an edge is made while t is refined.
        [[nodiscard]] split_floor::purpose purpose_of( const sized_tetrahedron& t ) const;
        /// Whether t is above the size or the radius-edge bound.
        [[nodiscard]] bool is_bad( index_t t ) const;
        [[nodiscard]] bool is_protected( index_t v ) const { return protected_vertices.radius( v ) > 0; }
        /// Whether t is bad only in shape, and lies near a small input angle.
        [[nodiscard]] bool left_to_protection_pass( index_t t, const vec& center ) const;
    };
} // namespace tetramesh::refine
