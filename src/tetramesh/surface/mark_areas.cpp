#include "tetramesh/surface/mark_areas.hpp"

#include "tetramesh/surface/connectivity.hpp"
#include "tetramesh/surface/outline.hpp"
#include "tetramesh/surface/outline_marker.hpp"
#include "tetramesh/surface/read_outlines.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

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

        // How much more the areas fall apart than they should. Ordered by how bad it is.
        struct damage
        {
            std::size_t separate_pieces = 0;
            std::size_t pieces = 0;
            std::size_t corners = 0;
            auto operator<=>( const damage& ) const = default;
        };

        struct attempt
        {
            split_surface surface;
            std::optional<std::size_t> empty_area;
            std::set<index_t> cut_corners; // where parts of an area only touch
            damage found;
        };

        // Marks the areas in outlines that move by up to the tolerance.
        class moving_marker
        {
        public:
            // exact: the marked copy of the input triangles `sources`, with the area numbers from 1 as
            // surface ids.
            moving_marker( const split_surface& unmarked, const split_surface& exact,
                           std::span<const index_t> sources, std::span<const area> areas, double tolerance )
                : m_unmarked( unmarked ), m_sources( sources ), m_areas( areas ), m_tolerance( tolerance )
            {
                std::map<std::int32_t, triangles> with_id;
                for ( index_t t = 0; t < exact.triangles().size(); ++t )
                    if ( const std::int32_t number = exact.surface_id( t ); number != 0 )
                        with_id[ areas[ static_cast<std::size_t>( number ) - 1 ].surface_id ].push_back(
                            exact.triangles()[ t ] );
                for ( const auto& [ id, of ] : with_id ) m_wanted.emplace( id, connectivity_of( of ) );
                for ( std::size_t i = 0; i < areas.size(); ++i )
                {
                    m_outlines.push_back( read_outlines( exact, static_cast<std::int32_t>( i + 1 ) ) );
                    for ( outline& o : m_outlines.back() ) o.source = sources[ o.source ];
                }
            }

            // Where an area falls apart, tries again without moving anything onto the corners there.
            // Returns the best attempt.
            [[nodiscard]] attempt run() const
            {
                attempt best = try_without( {} );
                std::set<index_t> avoided;
                for ( std::set<index_t> cut = best.cut_corners; !std::ranges::includes( avoided, cut ); )
                {
                    avoided.insert( cut.begin(), cut.end() );
                    attempt next = try_without( avoided );
                    if ( next.empty_area ) break;
                    cut = next.cut_corners;
                    if ( next.found < best.found ) best = std::move( next );
                }
                return best;
            }

        private:
            using triangles = std::vector<split_surface::triangle>;

            attempt try_without( const std::set<index_t>& avoided ) const
            {
                attempt out{ m_unmarked, {}, {}, {} };
                outline_marker marker( out.surface, m_tolerance, avoided );
                for ( std::size_t i = 0; i < m_areas.size() && !out.empty_area; ++i )
                    // An area under later ones has no outlines.
                    if ( !m_outlines[ i ].empty() && marker.mark( m_outlines[ i ], m_areas[ i ].surface_id ) == 0 )
                        out.empty_area = i;
                if ( !out.empty_area ) compare( out, marker.common_corners() );
                return out;
            }

            // vertices: per corner of the outlines.
            void compare( attempt& a, const std::unordered_map<index_t, index_t>& vertices ) const
            {
                std::map<std::int32_t, triangles> with_id;
                for ( const index_t source : m_sources )
                    for ( const index_t t : a.surface.parts( source ) )
                        with_id[ a.surface.surface_id( t ) ].push_back( a.surface.triangles()[ t ] );
                const auto excess = []( std::size_t found, std::size_t wanted )
                {
                    return found > wanted ? found - wanted : 0;
                };
                for ( const auto& [ id, wanted ] : m_wanted )
                {
                    const connectivity found = connectivity_of( with_id[ id ] );
                    a.found.separate_pieces += excess( found.separate_pieces, wanted.separate_pieces );
                    a.found.pieces += excess( found.pieces, wanted.pieces );
                    for ( const auto& [ corner, fans ] : wanted.fans )
                    {
                        const auto v = vertices.find( corner );
                        if ( v == vertices.end() ) continue;
                        const auto now = found.fans.find( v->second );
                        if ( now != found.fans.end() && now->second > fans ) a.cut_corners.insert( corner );
                    }
                }
                a.found.corners = a.cut_corners.size();
            }

            const split_surface& m_unmarked;
            std::span<const index_t> m_sources;
            std::span<const area> m_areas;
            double m_tolerance;
            std::vector<std::vector<outline>> m_outlines;   // per area
            std::map<std::int32_t, connectivity> m_wanted; // per surface id
        };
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

        attempt best = moving_marker( surface, exact, sources, areas, tolerance ).run();
        surface = std::move( best.surface );
        return best.empty_area;
    }
} // namespace tetramesh::surface
