#include <tetramesh/combine.hpp>

#include "tetramesh/arrangement/connect.hpp"
#include "tetramesh/arrangement/working_surface.hpp"
#include "tetramesh/combine/body_spaces.hpp"
#include "tetramesh/combine/interior_points.hpp"
#include "tetramesh/combine/short_edges.hpp"
#include "tetramesh/combine/split_bodies.hpp"
#include "tetramesh/support/guard.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>

namespace tetramesh
{
    namespace
    {
        [[nodiscard]] result<void> check( std::span<const body> bodies, const combine_options& given )
        {
            for ( const double x : { given.gap, given.tolerance } )
                if ( !std::isfinite( x ) || x < 0 )
                    return std::unexpected(
                        error{ error_code::invalid_input,
                               "combine_bodies: gap and tolerance must be finite and not negative" } );
            if ( bodies.empty() )
                return std::unexpected( error{ error_code::invalid_input, "combine_bodies: no bodies" } );
            std::size_t vertices = 0, triangles = 0;
            for ( std::size_t b = 0; b < bodies.size(); ++b )
            {
                const std::string who = "combine_bodies: body " + std::to_string( b ) + ": ";
                const surface_mesh_view& s = bodies[ b ].surface;
                if ( !s.segments.empty() )
                    return std::unexpected(
                        error{ error_code::unsupported_geometry, who + "constraint segments are not supported" } );
                validation_options options;
                options.threads = given.threads;
                const auto report = validate_surface( s, options );
                if ( report && report->is_valid() )
                {
                    vertices += s.coordinates.size() / 3;
                    triangles += s.triangles.size() / 3;
                    continue;
                }
                error e = report ? to_error( *report ) : report.error();
                e.message = who + e.message;
                return std::unexpected( std::move( e ) );
            }
            if ( vertices >= invalid_index || triangles >= invalid_index )
                return std::unexpected(
                    error{ error_code::unsupported_geometry, "combine_bodies: too many elements for 32-bit indices" } );
            return {};
        }

        // All bodies. The sources number the triangles of all bodies in their order.
        arrangement::working_surface together( std::span<const body> bodies )
        {
            arrangement::working_surface s;
            const bool has_ids = std::any_of( bodies.begin(), bodies.end(),
                                              []( const body& b )
                                              {
                                                  return !b.surface.surface_ids.empty();
                                              } );
            for ( std::size_t b = 0; b < bodies.size(); ++b )
            {
                const surface_mesh_view& of = bodies[ b ].surface;
                const auto first = static_cast<index_t>( s.points.size() );
                const auto points = geometry::to_points( of.coordinates );
                s.points.insert( s.points.end(), points.begin(), points.end() );
                for ( std::size_t t = 0; t < of.triangles.size() / 3; ++t )
                {
                    s.triangles.push_back( { first + of.triangles[ 3 * t ], first + of.triangles[ 3 * t + 1 ],
                                             first + of.triangles[ 3 * t + 2 ] } );
                    if ( has_ids ) s.surface_ids.push_back( of.surface_ids.empty() ? 0 : of.surface_ids[ t ] );
                    s.sources.push_back( static_cast<index_t>( s.sources.size() ) );
                    s.bodies.push_back( static_cast<index_t>( b ) );
                }
            }
            return s;
        }

        // Keeps the triangles between different regions. Sets `sides` to places in the list
        // returned.
        std::vector<combine::side_regions> keep_boundary( arrangement::working_surface& s,
                                                          const combine::body_spaces& spaces )
        {
            std::vector<combine::side_regions> regions;
            std::vector<char> removed( s.triangles.size(), 1 );
            s.sides.assign( s.triangles.size(), invalid_index );
            for ( const auto& [ t, of ] : spaces.boundary() )
            {
                removed[ t ] = 0;
                const auto same = std::find_if( regions.begin(), regions.end(),
                                                [ & ]( const combine::side_regions& x )
                                                {
                                                    return x.behind == of.behind && x.ahead == of.ahead;
                                                } );
                s.sides[ t ] = static_cast<index_t>( same - regions.begin() );
                if ( same == regions.end() ) regions.push_back( of );
            }
            s.remove_triangles( removed );
            return regions;
        }

        void write( const arrangement::working_surface& s, std::span<const body> bodies, combine_result& out )
        {
            std::vector<index_t> new_id( s.points.size(), invalid_index );
            for ( const arrangement::triple& t : s.triangles )
                for ( const index_t v : t )
                {
                    if ( new_id[ v ] == invalid_index )
                    {
                        new_id[ v ] = static_cast<index_t>( out.surface.coordinates.size() / 3 );
                        out.surface.coordinates.insert( out.surface.coordinates.end(), s.points[ v ].begin(),
                                                        s.points[ v ].end() );
                    }
                    out.surface.triangles.push_back( new_id[ v ] );
                }
            out.surface.surface_ids = s.surface_ids;
            // The sources are in ascending order.
            std::size_t b = 0, first = 0;
            for ( const index_t source : s.sources )
            {
                while ( source - first >= bodies[ b ].surface.triangles.size() / 3 )
                    first += bodies[ b++ ].surface.triangles.size() / 3;
                out.triangle_bodies.push_back( static_cast<index_t>( b ) );
                out.triangle_sources.push_back( static_cast<index_t>( source - first ) );
            }
        }

        [[nodiscard]] result<combine_result> run( std::span<const body> bodies, const combine_options& options )
        {
            if ( auto r = check( bodies, options ); !r ) return std::unexpected( r.error() );
            arrangement::working_surface s = together( bodies );
            const double distance = combine::split_bodies( s, options.gap, options.threads );
            std::vector<combine::region> of_bodies;
            for ( const body& b : bodies ) of_bodies.push_back( b.region_id );
            const combine::body_spaces spaces( s, of_bodies );
            const auto regions = keep_boundary( s, spaces );
            // Where points were moved onto edges, their triangles no longer fit exactly.
            if ( distance > 0 ) arrangement::join_edges( s, distance, false );
            if ( distance > 0 && options.tolerance > 0 ) combine::remove_short_edges( s, options.tolerance );
            s.sort_by_source();

            combine_result out;
            auto seeds = combine::interior_points( s, regions, spaces, options.threads );
            if ( !seeds )
                return std::unexpected(
                    error{ error_code::numerical_failure, "combine_bodies: a space between the bodies is too thin" } );
            out.region_seeds = std::move( *seeds );
            write( s, bodies, out );
            validation_options check_options;
            check_options.plc = true;
            check_options.threads = options.threads;
            auto remaining = validate_surface( out.surface.view(), check_options );
            if ( !remaining ) return std::unexpected( remaining.error() );
            out.remaining = std::move( *remaining );
            return out;
        }
    } // namespace

    result<combine_result> combine_bodies( std::span<const body> bodies, const combine_options& options )
    {
        return support::guard_with_indices( "combine_bodies",
                                            [ & ]
                                            {
                                                return run( bodies, options );
                                            } );
    }
} // namespace tetramesh
