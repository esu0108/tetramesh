#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>

#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/surface/check_arrays.hpp"
#include "tetramesh/surface/clip_by_volume.hpp"
#include "tetramesh/surface/find_planes.hpp"
#include "tetramesh/surface/mark_areas.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        std::unexpected<error> invalid( const std::string& what )
        {
            return std::unexpected( error{ error_code::invalid_input, what } );
        }

        [[nodiscard]] result<void> check_surface( const surface_mesh_view& input )
        {
            if ( auto r = surface::check_arrays( input, "imprint" ); !r ) return r;
            for ( std::size_t t = 0; t + 2 < input.triangles.size(); t += 3 )
                if ( input.triangles[ t ] == input.triangles[ t + 1 ] ||
                     input.triangles[ t + 1 ] == input.triangles[ t + 2 ] ||
                     input.triangles[ t + 2 ] == input.triangles[ t ] )
                    return invalid( "imprint: triangle " + std::to_string( t / 3 ) + " uses a vertex twice" );
            if ( !std::all_of( input.coordinates.begin(), input.coordinates.end(),
                               []( double c )
                               {
                                   return std::isfinite( c );
                               } ) )
                return invalid( "imprint: coordinate not finite" );
            return {};
        }

        [[nodiscard]] result<surface::half_spaces> half_spaces_of( const convex_volume& volume )
        {
            surface::half_spaces out;
            for ( const convex_volume::side& s : volume.sides )
            {
                const auto normal = geometry::unit_vector( s.normal );
                if ( !normal || !std::isfinite( s.offset ) ) return invalid( "imprint: a side of a volume is invalid" );
                out.push_back( { *normal, s.offset / geometry::dot( s.normal, *normal ) } );
            }
            if ( out.empty() ) return invalid( "imprint: a volume has no sides" );
            return out;
        }

        [[nodiscard]] result<imprint_result> run_imprint( const surface_mesh_view& input,
                                                          std::span<const imprint_area> areas,
                                                          const imprint_options& options )
        {
            if ( auto r = check_surface( input ); !r ) return std::unexpected( r.error() );
            if ( !std::isfinite( options.tolerance ) || options.tolerance < 0 )
                return invalid( "imprint: tolerance must be finite and not negative" );
            std::vector<surface::area> marked;
            for ( const imprint_area& a : areas )
            {
                surface::area& out = marked.emplace_back();
                out.surface_id = a.surface_id;
                for ( const convex_volume& volume : a.volumes )
                {
                    auto sides = half_spaces_of( volume );
                    if ( !sides ) return std::unexpected( sides.error() );
                    out.volumes.push_back( std::move( *sides ) );
                }
            }
            // As generate() merges the faces by default.
            surface::split_surface split(
                input, surface::to_merge_distance( input.coordinates, generate_options{}.coplanar_tolerance ) );
            if ( const auto empty = surface::mark_areas( split, marked, options.tolerance ) )
                return invalid( "imprint: no part of the surface is in area " + std::to_string( *empty ) );
            return imprint_result{ split.mesh(), split.sources() };
        }
    } // namespace

    result<imprint_result> imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                    const imprint_options& options )
    {
        return support::guard_with_indices( "imprint",
                                            [ & ]
                                            {
                                                return run_imprint( input, areas, options );
                                            } );
    }
} // namespace tetramesh
