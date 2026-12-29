#include "tetramesh/option_checks.hpp"

#include <tetramesh/sizing.hpp>

#include <cmath>

namespace tetramesh::detail
{
    namespace
    {
        // Also false for NaN.
        result<void> check_ratio( const std::string& who, const std::string& name, double ratio )
        {
            if ( !( ratio >= 0 ) ) return invalid_input( who, name + " must not be negative" );
            return {};
        }

        result<void> check_dihedral( const std::string& who, const std::string& name, double degrees )
        {
            if ( !( degrees >= 0 && degrees <= 90 ) ) return invalid_input( who, name + " must be in [0, 90]" );
            return {};
        }
    } // namespace

    std::unexpected<error> invalid_input( const std::string& who, const std::string& what )
    {
        return std::unexpected(
            error{ error_code::invalid_input, who + ": " + what, failure_stage::input_validation, {} } );
    }

    result<void> check_refinement( const std::string& who, const refinement_options& options )
    {
        if ( auto r = check_ratio( who, "refinement.max_radius_edge_ratio", options.max_radius_edge_ratio ); !r )
            return r;
        if ( !( options.feature_size_factor >= 0 ) || !std::isfinite( options.feature_size_factor ) )
            return invalid_input( who, "refinement.feature_size_factor must be finite and not negative" );
        return check_size( who, options.size );
    }

    result<void> check_optimization( const std::string& who, const std::optional<optimization_options>& options )
    {
        if ( !options ) return {};
        return check_dihedral( who, "optimization.min_dihedral_deg", options->min_dihedral_deg );
    }

    result<void> check_size( const std::string& who, const size_field& size )
    {
        if ( auto r = check_size_field( size ); !r ) return invalid_input( who, r.error().message );
        return {};
    }

    result<void> check_shape_limits( const std::string& who, double max_radius_edge_ratio, double min_dihedral_deg )
    {
        if ( auto r = check_ratio( who, "max_radius_edge_ratio", max_radius_edge_ratio ); !r ) return r;
        return check_dihedral( who, "min_dihedral_deg", min_dihedral_deg );
    }

    result<void> check_per_tetrahedron( const std::string& who, const std::string& name, std::size_t size,
                                        std::size_t tetrahedra )
    {
        if ( size != 0 && size != tetrahedra )
            return invalid_input( who, name + " must have one entry per tetrahedron" );
        return {};
    }
} // namespace tetramesh::detail
