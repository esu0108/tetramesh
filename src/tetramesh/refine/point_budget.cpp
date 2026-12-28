#include "tetramesh/refine/point_budget.hpp"

#include "tetramesh/support/parallel.hpp"
#include "tetramesh/support/splitmix64.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        // Shapes with small angles need more than others.
        constexpr double expected_per_input_point = 0.4, limit_per_input_point = 64.0;
        constexpr double expected_per_h3 = 6.0, limit_per_h3 = 40.0;
        constexpr double least_limit = 100000.0;
        constexpr std::size_t total_samples = 200000;
        constexpr double enough_samples = 100; // in a part of the size field

        struct sampled_tetrahedron
        {
            index_t t;
            double volume;
        };

        // The mean of 1 / h^3 at n random points.
        double mean_density( const refinement_state& state, index_t t, std::size_t n )
        {
            const auto& v = state.mesh.tr().tet( t ).v;
            support::splitmix64 random( 0x9E3779B97F4A7C15ull * ( std::uint64_t{ t } + 1 ) );
            double sum = 0;
            for ( std::size_t k = 0; k < n; ++k )
            {
                // Sorted uniform numbers give uniform barycentric coordinates.
                std::array<double, 3> u{};
                for ( double& x : u ) x = random.next_double();
                std::sort( u.begin(), u.end() );
                const std::array<double, 4> weight{ u[ 0 ], u[ 1 ] - u[ 0 ], u[ 2 ] - u[ 1 ], 1.0 - u[ 2 ] };
                vec x{ 0, 0, 0 };
                for ( std::size_t i = 0; i < 4; ++i ) x = add( x, scale( state.mesh.position( v[ i ] ), weight[ i ] ) );
                const double h = state.options.size->at( x, state.mesh.region_of( t ) );
                if ( h > 0 && std::isfinite( h ) ) sum += 1.0 / ( h * h * h );
            }
            return sum / static_cast<double>( n );
        }
    } // namespace

    point_forecast forecast_points( const refinement_state& state )
    {
        const delaunay::triangulation& tr = state.mesh.tr();
        const auto forecast = [ inputs = static_cast<double>( tr.store().input_count() ) ]( double integral )
        {
            // A tiny h must not overflow.
            const double limit = std::min( limit_per_h3 * integral, 1e12 );
            return point_forecast{ expected_per_input_point * inputs + expected_per_h3 * integral,
                                   static_cast<std::size_t>( limit_per_input_point * inputs + least_limit ) +
                                       static_cast<std::size_t>( limit ) };
        };
        if ( state.options.size == nullptr ) return forecast( 0 );
        std::vector<sampled_tetrahedron> tetrahedra;
        double total = 0;
        for ( index_t t = 0; t < tr.slot_count(); ++t )
        {
            if ( !state.mesh.is_tetrahedron( t ) ) continue;
            const auto& v = tr.tet( t ).v;
            const vec a = state.mesh.position( v[ 0 ] );
            const vec ab = sub( state.mesh.position( v[ 1 ] ), a ), ac = sub( state.mesh.position( v[ 2 ] ), a ),
                      ad = sub( state.mesh.position( v[ 3 ] ), a );
            const double volume = std::abs( dot( ab, cross( ac, ad ) ) ) / 6.0;
            if ( !( volume > 0 ) ) continue;
            tetrahedra.push_back( { t, volume } );
            total += volume;
        }
        if ( tetrahedra.empty() || !( total > 0 ) ) return forecast( 0 );
        const std::vector<double> parts = support::map_chunks<double>(
            tetrahedra.size(), 256, state.options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                double sum = 0;
                for ( std::size_t k = begin; k < end; ++k )
                {
                    const auto [ t, volume ] = tetrahedra[ k ];
                    const double share = std::ceil( static_cast<double>( total_samples ) * volume / total );
                    sum += volume *
                           mean_density( state, t, std::max<std::size_t>( 1, static_cast<std::size_t>( share ) ) );
                }
                return sum;
            } );
        // Smaller parts of the size field could be missed.
        const double sampled_volume = enough_samples * total / static_cast<double>( total_samples );
        const double integral = std::accumulate( parts.begin(), parts.end(),
                                                 state.options.size->density_missed_by_samples( sampled_volume ) );
        return forecast( integral );
    }
} // namespace tetramesh::refine
