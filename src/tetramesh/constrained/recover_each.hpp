#pragma once
// The order in which missing segments and facets are recovered, and the error if some are not.

#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/error.hpp>
#include <tetramesh/index.hpp>

#include <algorithm>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    /// make( constraint ): makes it by flips; false if that is not possible.
    /// split( constraint ): puts a point on it; false if that is not possible.
    /// Returns those that cannot be recovered.
    template <typename Constraint, typename Make, typename Split>
    std::vector<Constraint> recover_each( std::vector<Constraint> missing, const Make& make, const Split& split,
                                          const support::progress_scope& progress )
    {
        progress.estimate( 2 * static_cast<double>( missing.size() ) );
        // First without points, as each of them can make points for others unnecessary.
        bool may_split = false, any = true;
        while ( !missing.empty() && any )
        {
            any = !may_split;
            std::vector<Constraint> left;
            for ( Constraint& c : missing )
            {
                progress.advance();
                bool made = make( c );
                while ( !made && may_split && split( c ) )
                {
                    any = true;
                    made = make( c );
                }
                if ( made )
                    any = true;
                else
                    left.push_back( std::move( c ) );
            }
            missing = std::move( left );
            may_split = true;
        }
        return missing;
    }

    /// names: `per_constraint` ids for each that is missing.
    [[nodiscard]] inline std::unexpected<error> not_recovered( failure_stage stage, const std::string& kind,
                                                               std::vector<index_t> names, std::size_t per_constraint,
                                                               bool too_many_points )
    {
        const std::size_t count = names.size() / per_constraint;
        std::string message = std::to_string( count ) + " " + kind + "(s) not recovered: ";
        for ( std::size_t i = 0; i < std::min<std::size_t>( count, 10 ); ++i )
            for ( std::size_t k = 0; k < per_constraint; ++k )
                message += ( k > 0 ? "-" : i > 0 ? ", " : "" ) + std::to_string( names[ i * per_constraint + k ] );
        if ( count > 10 ) message += ", ...";
        if ( too_many_points ) message += " (too many points)";
        names.resize( std::min( names.size(), 1000 * per_constraint ) );
        return std::unexpected(
            error{ error_code::boundary_recovery_failure, std::move( message ), stage, std::move( names ) } );
    }
} // namespace tetramesh::constrained
