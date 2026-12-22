#include <tetramesh/sizing.hpp>

#include "tetramesh/geometry/point.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace tetramesh
{
    namespace
    {
        bool positive_finite( double x )
        {
            return std::isfinite( x ) && x > 0;
        }
    } // namespace

    result<void> check_size_field( const size_field& f )
    {
        auto bad = []( const std::string& what ) -> result<void>
        {
            return error{ error_code::invalid_input, "size_field: " + what };
        };
        if ( !( f.global_size == 0 || positive_finite( f.global_size ) ) )
            return bad( "global_size must be 0 or finite and positive" );
        for ( std::size_t i = 0; i < f.balls.size(); ++i )
        {
            const auto& b = f.balls[ i ];
            if ( !geometry::is_finite( b.center ) || !std::isfinite( b.radius ) || b.radius < 0 ||
                 !positive_finite( b.size ) )
            {
                return bad( "ball " + std::to_string( i ) + " is invalid" );
            }
        }
        for ( std::size_t i = 0; i < f.boxes.size(); ++i )
        {
            const auto& b = f.boxes[ i ];
            if ( !geometry::is_finite( b.min ) || !geometry::is_finite( b.max ) || b.min[ 0 ] > b.max[ 0 ] ||
                 b.min[ 1 ] > b.max[ 1 ] || b.min[ 2 ] > b.max[ 2 ] || !positive_finite( b.size ) )
            {
                return bad( "box " + std::to_string( i ) + " is invalid" );
            }
        }
        for ( std::size_t i = 0; i < f.regions.size(); ++i )
        {
            if ( !positive_finite( f.regions[ i ].size ) )
                return bad( "region size " + std::to_string( i ) + " is invalid" );
        }
        return {};
    }

    double evaluate_size( const size_field& f, const std::array<double, 3>& p, std::int32_t region_id )
    {
        double h = std::numeric_limits<double>::infinity();
        if ( f.global_size > 0 ) h = f.global_size;
        for ( const auto& b : f.balls )
        {
            const double dx = p[ 0 ] - b.center[ 0 ], dy = p[ 1 ] - b.center[ 1 ], dz = p[ 2 ] - b.center[ 2 ];
            if ( dx * dx + dy * dy + dz * dz <= b.radius * b.radius ) h = std::min( h, b.size );
        }
        for ( const auto& b : f.boxes )
        {
            if ( p[ 0 ] >= b.min[ 0 ] && p[ 0 ] <= b.max[ 0 ] && p[ 1 ] >= b.min[ 1 ] && p[ 1 ] <= b.max[ 1 ] &&
                 p[ 2 ] >= b.min[ 2 ] && p[ 2 ] <= b.max[ 2 ] )
            {
                h = std::min( h, b.size );
            }
        }
        for ( const auto& r : f.regions )
        {
            if ( r.region_id == region_id ) h = std::min( h, r.size );
        }
        if ( f.function )
        {
            const double v = f.function( p, region_id );
            if ( positive_finite( v ) ) h = std::min( h, v );
        }
        return h;
    }

    size_report analyze_size( const tet_mesh& mesh, const size_field& field )
    {
        size_report r;
        const std::size_t nt = mesh.tetrahedra.size() / 4;
        r.tetrahedra = nt;
        double sum = 0;
        std::size_t constrained = 0;
        for ( std::size_t t = 0; t < nt; ++t )
        {
            const index_t* v = &mesh.tetrahedra[ 4 * t ];
            std::array<double, 3> c{ 0, 0, 0 };
            double longest = 0;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                for ( std::size_t k = 0; k < 3; ++k ) c[ k ] += mesh.coordinates[ 3 * v[ i ] + k ] / 4;
                for ( std::size_t j = i + 1; j < 4; ++j )
                {
                    double d2 = 0;
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        const double d = mesh.coordinates[ 3 * v[ i ] + k ] - mesh.coordinates[ 3 * v[ j ] + k ];
                        d2 += d * d;
                    }
                    longest = std::max( longest, std::sqrt( d2 ) );
                }
            }
            const double h = evaluate_size( field, c, mesh.tetrahedron_regions[ t ] );
            if ( !std::isfinite( h ) ) continue;
            const double ratio = longest / h;
            ++constrained;
            sum += ratio;
            r.max_ratio = std::max( r.max_ratio, ratio );
            if ( ratio > 1.0 )
            {
                ++r.oversized;
                if ( r.violating.size() < 1000 ) r.violating.push_back( static_cast<index_t>( t ) );
            }
        }
        r.mean_ratio = constrained ? sum / static_cast<double>( constrained ) : 0.0;
        return r;
    }
} // namespace tetramesh
