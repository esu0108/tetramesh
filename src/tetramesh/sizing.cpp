#include <tetramesh/sizing.hpp>

#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace tetramesh
{
    namespace
    {
        bool positive_finite( double x )
        {
            return std::isfinite( x ) && x > 0;
        }

        std::unexpected<error> invalid( const std::string& what )
        {
            return std::unexpected( error{ error_code::invalid_input, what } );
        }

        // The corners of simplex i; nothing if a vertex is out of range.
        template <std::size_t N>
        std::optional<std::array<geometry::point3d, N>> corners_of( const surface_mesh_view& input,
                                                                    std::span<const index_t> vertices, std::size_t i )
        {
            std::array<geometry::point3d, N> p{};
            for ( std::size_t k = 0; k < N; ++k )
            {
                const std::size_t v = vertices[ N * i + k ];
                if ( v >= input.coordinates.size() / 3 ) return std::nullopt;
                p[ k ] = geometry::point_at( input.coordinates, vertices[ N * i + k ] );
            }
            return p;
        }

        // The corners of all.
        template <class Simplices>
        bool all_finite( const Simplices& simplices )
        {
            for ( const auto& corners : simplices )
                for ( const auto& p : corners )
                    if ( !geometry::is_finite( p ) ) return false;
            return true;
        }

        geometry::tetrahedron_corners corners_of( const tet_mesh& mesh, std::size_t t )
        {
            geometry::tetrahedron_corners p{};
            for ( std::size_t i = 0; i < 4; ++i )
                p[ i ] = geometry::point_at( mesh.coordinates, mesh.tetrahedra[ 4 * t + i ] );
            return p;
        }
    } // namespace

    result<void> check_size_field( const size_field& f )
    {
        auto bad = []( const std::string& what ) -> result<void>
        {
            return invalid( "size_field: " + what );
        };
        if ( !( f.global_size == 0 || positive_finite( f.global_size ) ) )
            return bad( "global_size must be 0 or finite and positive" );
        if ( !std::isfinite( f.gradation ) || f.gradation < 0 )
            return bad( "gradation must be finite and not negative" );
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
        for ( std::size_t i = 0; i < f.patches.size(); ++i )
        {
            const auto& p = f.patches[ i ];
            const std::string name = "patch " + std::to_string( i );
            if ( p.triangles.empty() && p.segments.empty() ) return bad( name + " has no triangles or segments" );
            if ( !positive_finite( p.size ) || !std::isfinite( p.distance ) || p.distance < 0 ||
                 !all_finite( p.triangles ) || !all_finite( p.segments ) )
                return bad( name + " is invalid" );
        }
        return {};
    }

    double evaluate_size( const size_field& field, const std::array<double, 3>& p, std::int32_t region_id )
    {
        return sizing::size_evaluator( field ).at( p, region_id );
    }

    result<size_field::patch> surface_patch( const surface_mesh_view& input, std::int32_t surface_id, double size,
                                             double distance )
    {
        size_field::patch patch{ {}, {}, distance, size };
        const std::size_t count = input.triangles.size() / 3;
        if ( !input.surface_ids.empty() && input.surface_ids.size() != count )
            return invalid( "surface_patch: surface_ids must have one entry per triangle" );
        for ( std::size_t t = 0; t < count; ++t )
        {
            if ( ( input.surface_ids.empty() ? 0 : input.surface_ids[ t ] ) != surface_id ) continue;
            const auto corners = corners_of<3>( input, input.triangles, t );
            if ( !corners ) return invalid( "surface_patch: triangle vertex out of range" );
            patch.triangles.push_back( *corners );
        }
        if ( patch.triangles.empty() )
            return invalid( "surface_patch: no triangle has the surface id " + std::to_string( surface_id ) );
        return patch;
    }

    result<size_field::patch> segment_patch( const surface_mesh_view& input, std::span<const index_t> segments,
                                             double size, double distance )
    {
        size_field::patch patch{ {}, {}, distance, size };
        if ( segments.empty() ) return invalid( "segment_patch: no segments" );
        for ( const std::size_t s : segments )
        {
            if ( s >= input.segments.size() / 2 )
                return invalid( "segment_patch: there is no segment " + std::to_string( s ) );
            const auto ends = corners_of<2>( input, input.segments, s );
            if ( !ends ) return invalid( "segment_patch: segment vertex out of range" );
            patch.segments.push_back( *ends );
        }
        return patch;
    }

    size_report analyze_size( const tet_mesh& mesh, const size_field& field )
    {
        size_report r;
        const std::vector<sizing::region_border> borders = sizing::region_borders( mesh );
        const sizing::size_evaluator size( field, borders );
        const std::size_t nt = mesh.tetrahedra.size() / 4;
        r.tetrahedra = nt;
        double sum = 0;
        std::size_t constrained = 0;
        for ( std::size_t t = 0; t < nt; ++t )
        {
            const auto corners = corners_of( mesh, t );
            const double h = size.of_tetrahedron( corners, mesh.tetrahedron_regions[ t ] );
            if ( !std::isfinite( h ) ) continue;
            double longest = 0;
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j )
                    longest = std::max( longest, geometry::length( geometry::sub( corners[ i ], corners[ j ] ) ) );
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
