#include "tetramesh/surface/mark_areas.hpp"

#include "tetramesh/surface/outline.hpp"
#include "tetramesh/surface/outline_marker.hpp"
#include "tetramesh/surface/read_outlines.hpp"

#include <tetramesh/index.hpp>

namespace tetramesh::surface
{
    namespace
    {
        // Returns the number of triangles.
        std::size_t mark_exactly( split_surface& surface, std::span<const half_spaces> volumes,
                                  std::int32_t surface_id )
        {
            std::size_t count = 0;
            for ( const half_spaces& volume : volumes )
                count += outline_marker( surface, 0 ).mark( clip_by_volume( surface, volume ), surface_id );
            return count;
        }

        std::optional<std::size_t> mark_exactly( split_surface& surface, std::span<const area> areas )
        {
            for ( std::size_t i = 0; i < areas.size(); ++i )
                if ( mark_exactly( surface, areas[ i ].volumes, areas[ i ].surface_id ) == 0 ) return i;
            return std::nullopt;
        }
    } // namespace

    std::optional<std::size_t> mark_areas( split_surface& surface, std::span<const area> areas, double tolerance )
    {
        if ( tolerance == 0 ) return mark_exactly( surface, areas );

        // If the outline of each volume moved on its own, there could be gaps between them. So
        // first find what the areas are together, on a copy.
        std::vector<half_spaces> volumes;
        std::vector<area> numbered = { areas.begin(), areas.end() };
        for ( std::size_t i = 0; i < areas.size(); ++i )
        {
            volumes.insert( volumes.end(), areas[ i ].volumes.begin(), areas[ i ].volumes.end() );
            numbered[ i ].surface_id = static_cast<std::int32_t>( i + 1 );
        }
        const std::vector<index_t> sources = triangles_near( surface, volumes );
        split_surface exact = surface.unsplit_part( sources );
        if ( const auto empty = mark_exactly( exact, numbered ) ) return empty;

        outline_marker marker( surface, tolerance );
        for ( std::size_t i = 0; i < areas.size(); ++i )
        {
            std::vector<outline> outlines = read_outlines( exact, numbered[ i ].surface_id );
            if ( outlines.empty() ) continue; // under later areas
            for ( outline& o : outlines ) o.source = sources[ o.source ];
            if ( marker.mark( outlines, areas[ i ].surface_id ) == 0 ) return i;
        }
        return std::nullopt;
    }
} // namespace tetramesh::surface
