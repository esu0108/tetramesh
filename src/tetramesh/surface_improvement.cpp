#include <tetramesh/surface_improvement.hpp>

#include "tetramesh/support/guard.hpp"
#include "tetramesh/surface/editable_surface.hpp"
#include "tetramesh/surface/thin_triangle_remover.hpp"

#include <tetramesh/validation.hpp>

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace tetramesh
{
    namespace
    {
        std::unexpected<error> invalid( const std::string& what )
        {
            return std::unexpected( error{ error_code::invalid_input, "improve_surface: " + what } );
        }

        [[nodiscard]] result<void> check( const surface_mesh_view& input, double tolerance,
                                          const improve_surface_options& options )
        {
            if ( !std::isfinite( tolerance ) || !( tolerance > 0 ) )
                return invalid( "tolerance must be finite and positive" );
            if ( !( options.min_angle_deg > 0 && options.min_angle_deg <= 60 ) )
                return invalid( "min_angle_deg must be positive and at most 60" );
            if ( !( options.sharp_angle_deg > 0 && options.sharp_angle_deg < 90 ) )
                return invalid( "sharp_angle_deg must be between 0 and 90" );
            validation_options any_surface;
            any_surface.plc = true;
            any_surface.threads = options.threads;
            const auto report = validate_surface( input, any_surface );
            if ( !report ) return std::unexpected( report.error() );
            if ( !report->is_valid() ) return std::unexpected( to_error( *report ) );
            return {};
        }

        improve_surface_result output( const surface_mesh_view& input, const surface::thin_triangle_remover& remover )
        {
            improve_surface_result out;
            out.deviation = remover.deviation();
            const surface::editable_surface& surface = remover.surface();
            std::vector<index_t> number( surface.vertex_count(), invalid_index );
            for ( std::size_t i = 0; i < surface.vertex_count(); ++i )
            {
                const auto v = static_cast<index_t>( i );
                if ( surface.is_removed( v ) ) continue;
                number[ v ] = static_cast<index_t>( out.vertex_sources.size() );
                out.vertex_sources.push_back( v );
                for ( const double x : surface.point( v ) ) out.surface.coordinates.push_back( x );
            }
            for ( std::size_t i = 0; i < surface.triangle_count(); ++i )
            {
                const auto t = static_cast<index_t>( i );
                if ( !surface.has_triangle( t ) ) continue;
                for ( const index_t v : surface.triangle( t ) ) out.surface.triangles.push_back( number[ v ] );
                if ( !input.surface_ids.empty() ) out.surface.surface_ids.push_back( input.surface_ids[ t ] );
                out.triangle_sources.push_back( t );
                if ( remover.is_thin( t ) ) ++out.thin_triangles;
            }
            for ( const index_t v : input.segments ) out.surface.segments.push_back( number[ v ] );
            return out;
        }
    } // namespace

    result<improve_surface_result> improve_surface( const surface_mesh_view& input, double tolerance,
                                                    const improve_surface_options& options )
    {
        return support::guard( "improve_surface",
                               [ & ]() -> result<improve_surface_result>
                               {
                                   if ( auto r = check( input, tolerance, options ); !r )
                                       return std::unexpected( r.error() );
                                   surface::thin_triangle_remover remover(
                                       input, { tolerance, options.min_angle_deg, options.sharp_angle_deg } );
                                   remover.run();
                                   return output( input, remover );
                               } );
    }
} // namespace tetramesh
