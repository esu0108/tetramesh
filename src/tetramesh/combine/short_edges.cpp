#include "tetramesh/combine/short_edges.hpp"

#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/surface/editable_surface.hpp"
#include "tetramesh/surface/kept_edges.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <optional>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

namespace tetramesh::combine
{
    using geometry::point3d;
    using support::triple;

    namespace
    {
        const double sharp_cosine = std::cos( 40 * std::numbers::pi / 180 );
        // Of the smallest angle that a triangle may get if it was larger before.
        const double thin_cotangent = 1 / std::tan( 5 * std::numbers::pi / 180 );
        // How far a vertex of a line without corners may be beside it, relative to the tolerance.
        constexpr double straightness = 0.1;
        // A removal can make others possible.
        constexpr int max_passes = 10;

        // Different for triangles of different sides or surface ids.
        std::vector<std::int32_t> group_ids( const working_surface& s )
        {
            std::map<std::pair<index_t, std::int32_t>, std::int32_t> ids;
            std::vector<std::int32_t> out;
            for ( std::size_t t = 0; t < s.triangles.size(); ++t )
                out.push_back( ids.try_emplace( { s.sides[ t ], s.surface_ids.empty() ? 0 : s.surface_ids[ t ] },
                                                static_cast<std::int32_t>( ids.size() ) )
                                   .first->second );
            return out;
        }

        class short_edge_remover
        {
        public:
            short_edge_remover( const surface_mesh_view& input, std::span<const std::int32_t> groups,
                                double tolerance )
                : m_tolerance( tolerance ), m_surface( input ), m_lines( m_surface, groups, sharp_cosine, tolerance ),
                  m_moved( m_surface.vertex_count(), 0 )
            {
            }

            void run()
            {
                for ( int pass = 0; pass < max_passes; ++pass )
                {
                    bool changed = false;
                    for ( const auto& [ length, a, b ] : short_edges() )
                    {
                        if ( !m_surface.has_edge( a, b ) ) continue;
                        auto first = move( a, b, length ), second = move( b, a, length );
                        if ( second && ( !first || second->cotangent < first->cotangent ) ) std::swap( first, second );
                        changed |= ( first && apply( *first ) ) || ( second && apply( *second ) );
                    }
                    if ( !changed ) return;
                }
            }

            [[nodiscard]] const surface::editable_surface& surface() const noexcept { return m_surface; }

        private:
            // Moves v onto the target.
            struct step
            {
                index_t v;
                index_t target;
                std::vector<index_t> old; // those with new triangles first
                std::vector<triple> now;
                std::vector<index_t> line; // neighbors of v along lines, without the target
                double cotangent;          // of the smallest angle of the new triangles
                double moved;
            };

            [[nodiscard]] double cotangent( const triple& t ) const
            {
                return geometry::largest_cotangent( m_surface.point( t[ 0 ] ), m_surface.point( t[ 1 ] ),
                                                    m_surface.point( t[ 2 ] ) );
            }

            [[nodiscard]] point3d normal( const triple& t ) const
            {
                return geometry::triangle_normal( m_surface.point( t[ 0 ] ), m_surface.point( t[ 1 ] ),
                                                  m_surface.point( t[ 2 ] ) );
            }

            // The shortest first.
            [[nodiscard]] std::vector<std::tuple<double, index_t, index_t>> short_edges() const
            {
                std::vector<std::tuple<double, index_t, index_t>> out;
                for ( std::size_t i = 0; i < m_surface.triangle_count(); ++i )
                {
                    const auto t = static_cast<index_t>( i );
                    if ( !m_surface.has_triangle( t ) ) continue;
                    const triple& x = m_surface.triangle( t );
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        const auto [ a, b ] = std::minmax( x[ k ], x[ ( k + 1 ) % 3 ] );
                        const double length =
                            geometry::length( geometry::sub( m_surface.point( a ), m_surface.point( b ) ) );
                        if ( length <= m_tolerance ) out.emplace_back( length, a, b );
                    }
                }
                std::sort( out.begin(), out.end() );
                out.erase( std::unique( out.begin(), out.end() ), out.end() );
                return out;
            }

            [[nodiscard]] std::vector<index_t> neighbors( index_t v ) const
            {
                std::vector<index_t> out;
                for ( const index_t t : m_surface.triangles_at( v ) )
                    for ( const index_t w : m_surface.triangle( t ) )
                        if ( w != v ) out.push_back( w );
                std::sort( out.begin(), out.end() );
                out.erase( std::unique( out.begin(), out.end() ), out.end() );
                return out;
            }

            // Nothing if this would change more than the positions.
            [[nodiscard]] std::optional<step> move( index_t v, index_t target, double length ) const
            {
                step s{ v, target, {}, {}, {}, 0, m_moved[ v ] + length };
                if ( s.moved > m_tolerance ) return std::nullopt;
                const std::vector<index_t> around = neighbors( v );
                for ( const index_t w : around )
                    if ( w != target && m_lines.contains( v, w ) ) s.line.push_back( w );
                if ( !keeps_lines( s ) || !keeps_topology( v, target, around ) || !find_triangles( s ) )
                    return std::nullopt;
                return s;
            }

            // On a line, only along it; not where it ends, branches or has a corner.
            [[nodiscard]] bool keeps_lines( const step& s ) const
            {
                if ( !m_lines.contains( s.v, s.target ) ) return s.line.empty();
                return s.line.size() == 1 && !turns( s.line.front(), s.v, s.target );
            }

            // Sets the triangles of the step. False if one would get a bad shape.
            [[nodiscard]] bool find_triangles( step& s ) const
            {
                std::vector<index_t> collapsed;
                for ( const index_t t : m_surface.triangles_at( s.v ) )
                {
                    const triple& before = m_surface.triangle( t );
                    if ( support::place_of( before, s.target ) < 3 )
                    {
                        collapsed.push_back( t );
                        continue;
                    }
                    triple after = before;
                    after[ support::place_of( before, s.v ) ] = s.target;
                    if ( !keeps_shape( before, after ) ) return false;
                    s.old.push_back( t );
                    s.now.push_back( after );
                    s.cotangent = std::max( s.cotangent, cotangent( after ) );
                }
                s.old.insert( s.old.end(), collapsed.begin(), collapsed.end() );
                return !s.now.empty();
            }

            // Whether the triangle neither turns nor becomes thin.
            [[nodiscard]] bool keeps_shape( const triple& before, const triple& after ) const
            {
                const point3d from = normal( before ), to = normal( after );
                // Triangles narrower than the tolerance have no direction to keep.
                const bool wide = geometry::length( from ) > m_tolerance * longest_edge( after );
                const double cosine = geometry::dot( from, to ) / ( geometry::length( from ) * geometry::length( to ) );
                return cosine > ( wide ? sharp_cosine : 0 ) &&
                       cotangent( after ) <= std::max( thin_cotangent, cotangent( before ) );
            }

            [[nodiscard]] double longest_edge( const triple& t ) const
            {
                double longest = 0;
                for ( std::size_t k = 0; k < 3; ++k )
                    longest = std::max( longest, geometry::point_distance2( m_surface.point( t[ k ] ),
                                                                            m_surface.point( t[ ( k + 1 ) % 3 ] ) ) );
                return std::sqrt( longest );
            }

            // Whether the line u v target has a corner at v. Next to short edges, its direction
            // means nothing.
            [[nodiscard]] bool turns( index_t u, index_t v, index_t target ) const
            {
                const double distance2 = geometry::segment_distance2( m_surface.point( v ), m_surface.point( u ),
                                                                      m_surface.point( target ) );
                const double length2 = geometry::point_distance2( m_surface.point( v ), m_surface.point( target ) );
                return distance2 > ( 1 - sharp_cosine * sharp_cosine ) * length2 &&
                       distance2 > straightness * straightness * m_tolerance * m_tolerance;
            }

            // The common neighbors must be those in the triangles at the edge, and no two triangles
            // may become the same.
            [[nodiscard]] bool keeps_topology( index_t v, index_t target, const std::vector<index_t>& around ) const
            {
                for ( const index_t w : around )
                    if ( w != target && m_surface.has_edge( w, target ) && !m_surface.has_face( v, target, w ) )
                        return false;
                for ( const index_t t : m_surface.triangles_at( v ) )
                {
                    const triple& x = m_surface.triangle( t );
                    const std::size_t i = support::place_of( x, v );
                    const index_t a = x[ ( i + 1 ) % 3 ], b = x[ ( i + 2 ) % 3 ];
                    if ( a != target && b != target && m_surface.has_face( target, a, b ) ) return false;
                }
                return true;
            }

            bool apply( const step& s )
            {
                if ( m_surface.has_conflicts( s.old, s.now ) ) return false;
                m_surface.replace( s.old, s.now );
                for ( const index_t w : s.line ) m_lines.add( s.target, w );
                m_moved[ s.target ] = std::max( m_moved[ s.target ], s.moved );
                return true;
            }

            double m_tolerance;
            surface::editable_surface m_surface;
            surface::kept_edges m_lines;
            std::vector<double> m_moved; // per vertex: how far the points that became it have moved, at most
        };
    } // namespace

    void remove_short_edges( working_surface& s, double tolerance )
    {
        // Without unused vertices, which would be in the way.
        const std::vector<index_t> used = s.used_vertices();
        std::vector<index_t> place( s.points.size(), invalid_index );
        std::vector<double> coordinates;
        for ( const index_t v : used )
        {
            place[ v ] = static_cast<index_t>( coordinates.size() / 3 );
            coordinates.insert( coordinates.end(), s.points[ v ].begin(), s.points[ v ].end() );
        }
        std::vector<index_t> triangles;
        for ( const triple& t : s.triangles )
            for ( const index_t v : t ) triangles.push_back( place[ v ] );

        const auto groups = group_ids( s );
        short_edge_remover remover( { coordinates, triangles }, groups, tolerance );
        remover.run();
        std::vector<char> removed( s.triangles.size(), 0 );
        for ( std::size_t t = 0; t < s.triangles.size(); ++t )
        {
            const auto id = static_cast<index_t>( t );
            removed[ t ] = !remover.surface().has_triangle( id );
            if ( removed[ t ] ) continue;
            for ( std::size_t i = 0; i < 3; ++i ) s.triangles[ t ][ i ] = used[ remover.surface().triangle( id )[ i ] ];
        }
        s.remove_triangles( removed );
    }
} // namespace tetramesh::combine
