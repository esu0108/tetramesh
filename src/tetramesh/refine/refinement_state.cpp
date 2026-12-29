#include "tetramesh/refine/refinement_state.hpp"

#include "tetramesh/geometry/tetrahedron_shape.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        std::vector<index_t> triangles_and_segments( std::span<const index_t> triangles,
                                                     std::span<const index_t> segments )
        {
            std::vector<index_t> all( triangles.begin(), triangles.end() );
            for ( std::size_t s = 0; s + 1 < segments.size(); s += 2 )
                all.insert( all.end(), { segments[ s ], segments[ s + 1 ], segments[ s + 1 ] } );
            return all;
        }
    } // namespace

    refinement_state::refinement_state( constrained_mesh& working, std::span<const index_t> triangles,
                                        const refine_options& opt )
        : mesh( working ), options( opt ), given_points( working.tr().store().size() ),
          field_triangles( triangles_and_segments( triangles, options.segments ) ),
          facets( mesh.tr().store(), triangles, options.triangle_facets, field ),
          floor( mesh, options.size, options.feature_size_factor ), protected_vertices( mesh, protection )
    {
        const geometry::point_store& store = mesh.tr().store();
        for ( index_t v = 0; v < store.input_count(); ++v ) input_bounds.include( store.approx( v ) );
        if ( floor.has_local() || facets.grouped() )
            field = feature_field( store, field_triangles, options.threads );
    }

    result<void> refinement_state::init_chains()
    {
        for ( const auto& [ k, segment ] : mesh.edges() )
            for ( const index_t v : edge_vertices( k ) )
            {
                const double t = segment_parameter( mesh.tr().store(), v, segment );
                if ( !std::isfinite( t ) )
                    return std::unexpected(
                        error{ error_code::internal_error, "refine: subsegment endpoint is not on its segment" } );
                chains.add( { segment, t, v } );
            }
        return {};
    }

    void refinement_state::init_limits( std::span<const index_t> triangles )
    {
        double shortest = std::numeric_limits<double>::infinity();
        for ( const auto& [ k, segment ] : mesh.edges() ) shortest = std::min( shortest, edge_length( k ) );
        if ( options.size != nullptr && options.size->global_size() > 0 )
            shortest = std::min( shortest, options.size->global_size() );
        floor.set_global( edge_floor::global_ratio * shortest );
        if ( floor.has_local() ) floor.init_feature_size( field, options.threads );
        options.progress.check();
        protection = protection_regions::build( mesh, triangles, options.triangle_facets, options.segments,
                                                options.size, options.threads );
        protected_vertices.look_up_all( options.threads );
    }

    std::vector<index_t> refinement_state::compact()
    {
        std::vector<index_t> new_id = mesh.compact();
        protected_vertices = vertex_protection( mesh, protection );
        if ( floor.has_local() ) floor.rename_vertices( new_id );
        return new_id;
    }

    double refinement_state::shortest_edge( const tetrahedron_vertices& v ) const
    {
        double shortest2 = std::numeric_limits<double>::infinity();
        for_each_edge( v,
                       [ & ]( index_t a, index_t b )
                       {
                           const vec e = sub( mesh.position( a ), mesh.position( b ) );
                           shortest2 = std::min( shortest2, dot( e, e ) );
                       } );
        return std::sqrt( shortest2 );
    }

    std::array<index_t, 2> refinement_state::longest_edge( const tetrahedron_vertices& v ) const
    {
        std::array<index_t, 2> longest{ v[ 0 ], v[ 1 ] };
        double longest2 = -1;
        for_each_edge( v,
                       [ & ]( index_t a, index_t b )
                       {
                           const vec e = sub( mesh.position( a ), mesh.position( b ) );
                           if ( const double l2 = dot( e, e ); l2 > longest2 )
                           {
                               longest2 = l2;
                               longest = { a, b };
                           }
                       } );
        return longest;
    }

    double refinement_state::size_of( const sized_tetrahedron& t ) const
    {
        const auto& v = t.v;
        return options.size->of_tetrahedron(
            { mesh.position( v[ 0 ] ), mesh.position( v[ 1 ] ), mesh.position( v[ 2 ] ), mesh.position( v[ 3 ] ) },
            t.region );
    }

    bool refinement_state::too_large( index_t t ) const
    {
        return purpose_of( sized( t ) ).is_size();
    }

    split_floor::purpose refinement_state::purpose_of( const sized_tetrahedron& t ) const
    {
        if ( options.size == nullptr ) return {};
        const auto [ a, b ] = longest_edge( t.v );
        const double size = size_of( t );
        return length( sub( mesh.position( a ), mesh.position( b ) ) ) > size ? split_floor::to_meet( size )
                                                                              : split_floor::purpose();
    }

    bool refinement_state::is_bad( index_t t ) const
    {
        if ( size_only ) return too_large( t );
        const auto& v = mesh.tr().tet( t ).v;
        const auto shape = geometry::size_shape_of( mesh.position( v[ 0 ] ), mesh.position( v[ 1 ] ),
                                                    mesh.position( v[ 2 ] ), mesh.position( v[ 3 ] ) );
        if ( options.max_radius_edge_ratio > 0 && shape.radius_edge_ratio > options.max_radius_edge_ratio ) return true;
        return options.size != nullptr && shape.longest_edge > size_of( sized( t ) );
    }

    bool refinement_state::left_to_protection_pass( index_t t, const vec& center ) const
    {
        if ( too_large( t ) ) return false;
        const auto& v = mesh.tr().tet( t ).v;
        return protection.contains( center ) || std::any_of( v.begin(), v.end(),
                                                             [ & ]( index_t x )
                                                             {
                                                                 return is_protected( x );
                                                             } );
    }
} // namespace tetramesh::refine
