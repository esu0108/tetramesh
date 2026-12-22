#include <tetramesh/imprint.hpp>

#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/surface/mark_volume.hpp"
#include "tetramesh/surface/split_surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace tetramesh
{
    namespace
    {
        error invalid( const std::string& what )
        {
            return { error_code::invalid_input, what };
        }

        result<void> check_surface( const surface_mesh_view& input )
        {
            const std::size_t vertices = input.coordinates.size() / 3;
            const auto out_of_range = [ vertices ]( index_t v )
            {
                return v >= vertices;
            };
            if ( input.coordinates.size() % 3 != 0 || input.triangles.size() % 3 != 0 ||
                 input.segments.size() % 2 != 0 )
                return invalid( "imprint: an array of the surface has an invalid size" );
            if ( !input.surface_ids.empty() && input.surface_ids.size() != input.triangles.size() / 3 )
                return invalid( "imprint: surface_ids must have one entry per triangle" );
            if ( std::any_of( input.triangles.begin(), input.triangles.end(), out_of_range ) ||
                 std::any_of( input.segments.begin(), input.segments.end(), out_of_range ) )
                return invalid( "imprint: vertex index out of range" );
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

        result<std::vector<surface::half_space>> half_spaces_of( const convex_volume& volume )
        {
            std::vector<surface::half_space> out;
            for ( const convex_volume::side& s : volume.sides )
            {
                const auto normal = geometry::unit_vector( s.normal );
                if ( !normal || !std::isfinite( s.offset ) ) return invalid( "imprint: a side of a volume is invalid" );
                out.push_back( { *normal, s.offset / geometry::dot( s.normal, *normal ) } );
            }
            if ( out.empty() ) return invalid( "imprint: a volume has no sides" );
            return out;
        }

        result<imprint_result> run_imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                            const imprint_options& options )
        {
            if ( auto r = check_surface( input ); !r ) return r.error();
            if ( !std::isfinite( options.tolerance ) || options.tolerance < 0 )
                return invalid( "imprint: tolerance must be finite and not negative" );
            surface::split_surface split( input );
            for ( std::size_t i = 0; i < areas.size(); ++i )
            {
                std::size_t marked = 0;
                for ( const convex_volume& volume : areas[ i ].volumes )
                {
                    const auto sides = half_spaces_of( volume );
                    if ( !sides ) return sides.error();
                    marked += surface::mark_volume( split, *sides, options.tolerance, areas[ i ].surface_id );
                }
                if ( marked == 0 )
                    return invalid( "imprint: no part of the surface is in area " + std::to_string( i ) );
            }
            return imprint_result{ split.mesh(), split.sources() };
        }
    } // namespace

    result<imprint_result> imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                    const imprint_options& options )
    {
        return support::guard_memory( "imprint",
                                      [ & ]() -> result<imprint_result>
                                      {
                                          try
                                          {
                                              return run_imprint( input, areas, options );
                                          }
                                          catch ( const std::length_error& )
                                          {
                                              return error{ error_code::unsupported_geometry,
                                                            "imprint: too many elements for 32-bit indices" };
                                          }
                                      } );
    }
} // namespace tetramesh
