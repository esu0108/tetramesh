#include "tetramesh/surface/check_arrays.hpp"

#include <algorithm>
#include <cstddef>

namespace tetramesh::surface
{
    result<void> check_sizes( const surface_mesh_view& surface, const std::string& who )
    {
        const auto invalid = [ & ]( const std::string& what )
        {
            return std::unexpected( error{ error_code::invalid_input, who + ": " + what } );
        };
        if ( surface.coordinates.size() % 3 != 0 || surface.triangles.size() % 3 != 0 )
            return invalid( "coordinate and triangle array sizes must be multiples of 3" );
        if ( surface.segments.size() % 2 != 0 ) return invalid( "the segment array size must be a multiple of 2" );
        if ( !surface.surface_ids.empty() && surface.surface_ids.size() != surface.triangles.size() / 3 )
            return invalid( "surface_ids must be empty or have one entry per triangle" );
        if ( !checked_index( surface.coordinates.size() / 3 ) || !checked_index( surface.triangles.size() / 3 ) )
            return std::unexpected(
                error{ error_code::unsupported_geometry, who + ": element count exceeds the 32-bit index range" } );
        return {};
    }

    result<void> check_arrays( const surface_mesh_view& surface, const std::string& who )
    {
        if ( auto r = check_sizes( surface, who ); !r ) return r;
        const auto out_of_range = [ & ]( index_t v )
        {
            return v >= surface.coordinates.size() / 3;
        };
        if ( std::any_of( surface.triangles.begin(), surface.triangles.end(), out_of_range ) ||
             std::any_of( surface.segments.begin(), surface.segments.end(), out_of_range ) )
            return std::unexpected( error{ error_code::invalid_input, who + ": vertex index out of range" } );
        return {};
    }
} // namespace tetramesh::surface
