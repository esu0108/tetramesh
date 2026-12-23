#include <tetramesh/error.hpp>
#include <tetramesh/progress.hpp>
#include <tetramesh/version.hpp>

#include <string_view>

namespace tetramesh
{
    version_info version() noexcept
    {
        return version_info{ TETRAMESH_VERSION_MAJOR, TETRAMESH_VERSION_MINOR, TETRAMESH_VERSION_PATCH };
    }

    std::string_view version_string() noexcept
    {
        return TETRAMESH_VERSION_STRING;
    }

    std::string_view to_string( error_code code ) noexcept
    {
        switch ( code )
        {
        case error_code::invalid_input:
            return "invalid_input";
        case error_code::unsupported_geometry:
            return "unsupported_geometry";
        case error_code::numerical_failure:
            return "numerical_failure";
        case error_code::boundary_recovery_failure:
            return "boundary_recovery_failure";
        case error_code::refinement_failure:
            return "refinement_failure";
        case error_code::out_of_memory:
            return "out_of_memory";
        case error_code::cancelled:
            return "cancelled";
        case error_code::internal_error:
            return "internal_error";
        }
        return "unknown";
    }

    std::string_view to_string( progress_stage stage ) noexcept
    {
        switch ( stage )
        {
        case progress_stage::input_validation:
            return "input_validation";
        case progress_stage::tetrahedralization:
            return "tetrahedralization";
        case progress_stage::boundary_recovery:
            return "boundary_recovery";
        case progress_stage::refinement:
            return "refinement";
        case progress_stage::coarsening:
            return "coarsening";
        case progress_stage::anisotropic_adaptation:
            return "anisotropic_adaptation";
        case progress_stage::optimization:
            return "optimization";
        case progress_stage::output:
            return "output";
        }
        return "unknown";
    }

    std::string_view to_string( failure_stage stage ) noexcept
    {
        switch ( stage )
        {
        case failure_stage::unspecified:
            return "unspecified";
        case failure_stage::input_validation:
            return "input_validation";
        case failure_stage::delaunay:
            return "delaunay";
        case failure_stage::segment_recovery:
            return "segment_recovery";
        case failure_stage::facet_recovery:
            return "facet_recovery";
        case failure_stage::region_classification:
            return "region_classification";
        case failure_stage::output_validation:
            return "output_validation";
        }
        return "unknown";
    }
} // namespace tetramesh
