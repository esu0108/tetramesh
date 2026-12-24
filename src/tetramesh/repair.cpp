#include <tetramesh/repair.hpp>

#include "tetramesh/repair/connect.hpp"
#include "tetramesh/repair/fill_holes.hpp"
#include "tetramesh/repair/intersections.hpp"
#include "tetramesh/repair/pieces.hpp"
#include "tetramesh/repair/working_surface.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/surface/check_arrays.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace tetramesh
{
    namespace
    {
        error invalid( const std::string& what )
        {
            return { error_code::invalid_input, "repair_surface: " + what };
        }

        result<void> check( const surface_mesh_view& input, const repair_options& options )
        {
            const auto valid_length = []( double x )
            {
                return std::isfinite( x ) && x >= 0;
            };
            if ( !valid_length( options.tolerance ) ) return invalid( "tolerance must be finite and not negative" );
            if ( !valid_length( options.min_piece_size ) )
                return invalid( "min_piece_size must be finite and not negative" );
            return surface::check_arrays( input, "repair_surface" );
        }

        repair::working_surface working_copy( const surface_mesh_view& input )
        {
            repair::working_surface s;
            s.points = geometry::to_points( input.coordinates );
            for ( std::size_t i = 0; i < input.triangles.size(); i += 3 )
                s.triangles.push_back( { input.triangles[ i ], input.triangles[ i + 1 ], input.triangles[ i + 2 ] } );
            s.surface_ids.assign( input.surface_ids.begin(), input.surface_ids.end() );
            s.sources.resize( s.triangles.size() );
            s.bodies.resize( s.triangles.size() );
            std::iota( s.sources.begin(), s.sources.end(), index_t{ 0 } );
            for ( std::size_t i = 0; i < input.segments.size(); i += 2 )
                s.segments.push_back( { input.segments[ i ], input.segments[ i + 1 ] } );
            return s;
        }

        std::size_t remove_not_finite( repair::working_surface& s )
        {
            const auto is_finite = [ & ]( index_t v )
            {
                return geometry::is_finite( s.points[ v ] );
            };
            std::vector<char> removed( s.triangles.size(), 0 );
            for ( std::size_t t = 0; t < s.triangles.size(); ++t )
                removed[ t ] = !std::all_of( s.triangles[ t ].begin(), s.triangles[ t ].end(), is_finite );
            std::erase_if( s.segments,
                           [ & ]( const std::array<index_t, 2>& x )
                           {
                               return !is_finite( x[ 0 ] ) || !is_finite( x[ 1 ] );
                           } );
            return s.remove_triangles( removed );
        }

        // Leaves out vertices that no triangle or segment uses.
        void write( const repair::working_surface& s, std::size_t input_vertices, repair_result& out )
        {
            std::vector<index_t> new_id( s.points.size(), invalid_index );
            for ( const repair::triple& t : s.triangles )
                for ( const index_t v : t ) new_id[ v ] = 0;
            for ( const auto& [ a, b ] : s.segments ) new_id[ a ] = new_id[ b ] = 0;
            for ( std::size_t v = 0; v < s.points.size(); ++v )
            {
                if ( new_id[ v ] == invalid_index ) continue;
                new_id[ v ] = static_cast<index_t>( out.vertex_sources.size() );
                out.vertex_sources.push_back( v < input_vertices ? static_cast<index_t>( v ) : invalid_index );
                out.surface.coordinates.insert( out.surface.coordinates.end(), s.points[ v ].begin(),
                                                s.points[ v ].end() );
            }
            for ( const repair::triple& t : s.triangles )
                for ( const index_t v : t ) out.surface.triangles.push_back( new_id[ v ] );
            for ( const auto& [ a, b ] : s.segments )
                out.surface.segments.insert( out.surface.segments.end(), { new_id[ a ], new_id[ b ] } );
            out.surface.surface_ids = s.surface_ids;
            out.triangle_sources = s.sources;
        }

        // Joins what should share vertices and edges, and removes what is left over.
        void join( repair::working_surface& s, double tolerance, bool closed, repair_counts& counts )
        {
            const auto remove_invalid = [ & ]
            {
                counts.removed_triangles += repair::remove_invalid_triangles( s, closed );
            };
            remove_invalid(); // copies hide open edges
            if ( tolerance > 0 )
            {
                counts.merged_vertices += repair::merge_open_vertices( s, tolerance );
                remove_invalid(); // the merge makes thin ones collapse
            }
            counts.split_edges += repair::split_open_edges( s, tolerance );
            remove_invalid(); // the splits can make copies
            if ( closed ) counts.removed_flaps += repair::remove_flaps( s );
        }

        // For everything that is not part of a closed body.
        void repair_open_parts( repair::working_surface& s, const repair_options& options, repair_counts& counts )
        {
            join( s, options.tolerance, !options.plc, counts );
            if ( options.plc ) return;
            counts.flipped_triangles = repair::orient( s );
            if ( !options.fill_holes ) return;
            // Intersections are resolved afterwards.
            const repair::hole_counts holes =
                repair::fill_holes( s, options.hole_surface_id, options.resolve_intersections );
            counts.filled_holes = holes.filled;
            counts.open_holes = holes.left;
        }

        // Relative to the size of the surface. Coordinates that should be equal differ by a
        // few units in the last place, about 1e-16; those of computed points by more.
        constexpr double coordinate_rounding = 1e-13;
        constexpr double point_rounding = 1e-11;

        // The pieces of the surface that meet others or themselves are marked. In these,
        // coordinates that differ only by rounding are made equal. No marks at all: there are
        // no such pieces.
        struct contacts
        {
            repair::working_surface surface;
            std::vector<std::array<index_t, 2>> intersections;
            std::vector<char> marked; // per triangle
        };
        contacts find_contacts( const repair::working_surface& s, double size, unsigned threads )
        {
            contacts out{ s, {}, {} };
            repair::align_coordinates( out.surface, coordinate_rounding * size );
            repair::merge_equal_vertices( out.surface );
            out.intersections = repair::find_intersections( out.surface, threads );
            std::vector<index_t> meeting;
            for ( const auto& p : out.intersections ) meeting.insert( meeting.end(), p.begin(), p.end() );
            for ( std::size_t t = 0; t < s.triangles.size(); ++t )
                if ( out.surface.triangles[ t ] != s.triangles[ t ] ) meeting.push_back( static_cast<index_t>( t ) );
            out.marked = repair::pieces_with_contact( out.surface, meeting );
            for ( std::size_t t = 0; t < s.triangles.size(); ++t )
                for ( const index_t v : out.surface.triangles[ t ] )
                    if ( !out.marked[ t ] ) out.surface.points[ v ] = s.points[ v ];
            if ( std::find( out.marked.begin(), out.marked.end(), 1 ) == out.marked.end() ) out.marked.clear();
            return out;
        }

        void resolve_intersections( repair::working_surface& s, const repair_options& options, repair_counts& counts )
        {
            const double size = s.extent();
            contacts found = find_contacts( s, size, options.threads );
            if ( found.marked.empty() ) return;
            s = std::move( found.surface );
            const double tolerance = std::max( point_rounding * size, options.tolerance );
            if ( !options.plc ) repair::turn_outward( s, found.marked );
            const std::size_t before = found.intersections.size();
            const std::size_t left = repair::split_intersections( s, std::move( found.intersections ), tolerance,
                                                                  found.marked, options.threads );
            counts.resolved_intersections = before - std::min( before, left );
            if ( !options.plc ) repair::keep_boundary( s, found.marked );
            // Where points were moved onto edges, their triangles no longer fit exactly.
            repair_counts not_reported;
            join( s, tolerance, !options.plc, not_reported );
            if ( !options.plc && options.fill_holes ) repair::fill_holes( s, options.hole_surface_id, false );
            repair::split_segments( s, tolerance );
        }

        result<repair_result> run_repair( const surface_mesh_view& input, const repair_options& options )
        {
            if ( auto r = check( input, options ); !r ) return r.error();
            repair_result out;
            repair::working_surface s = working_copy( input );
            out.counts.removed_triangles = remove_not_finite( s );
            // Before vertices of different bodies are merged.
            repair::find_bodies( s );
            out.counts.merged_vertices = repair::merge_equal_vertices( s );
            const repair::working_surface closed = repair::take_closed_bodies( s );
            repair_open_parts( s, options, out.counts );
            repair::find_bodies( s );
            s.append( closed );
            if ( options.min_piece_size > 0 )
                out.counts.removed_pieces = repair::remove_small_pieces( s, options.min_piece_size );
            if ( options.resolve_intersections ) resolve_intersections( s, options, out.counts );
            s.sort_by_source();
            write( s, input.coordinates.size() / 3, out );
            validation_options check_options;
            check_options.plc = options.plc;
            check_options.threads = options.threads;
            auto remaining = validate_surface( out.surface.view(), check_options );
            if ( !remaining ) return remaining.error();
            out.remaining = std::move( *remaining );
            return out;
        }
    } // namespace

    result<repair_result> repair_surface( const surface_mesh_view& input, const repair_options& options )
    {
        return support::guard( "repair_surface",
                               [ & ]() -> result<repair_result>
                               {
                                   try
                                   {
                                       return run_repair( input, options );
                                   }
                                   catch ( const std::length_error& )
                                   {
                                       return error{ error_code::unsupported_geometry,
                                                     "repair_surface: too many elements for 32-bit indices" };
                                   }
                               } );
    }
} // namespace tetramesh
