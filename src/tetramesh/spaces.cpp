#include "tetramesh/spaces.hpp"

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::detail
{
    namespace
    {
        using delaunay::triangulation;
        using geometry::point3d;
        using geometry::sign;
        using support::triple;

        std::unexpected<error> region_error( error_code code, std::string message, std::vector<index_t> elements = {} )
        {
            return std::unexpected(
                error{ code, std::move( message ), failure_stage::region_classification, std::move( elements ) } );
        }

        class space_classifier
        {
        public:
            space_classifier( const triangulation& tr, const editing::face_map& faces,
                              std::span<const region_seed> seeds, bool plc, unsigned threads )
                : m_tr( tr ), m_faces( faces ), m_seeds( seeds ), m_plc( plc ), m_threads( threads )
            {
            }

            [[nodiscard]] result<space_classification> run()
            {
                find_facets();
                find_components();
                if ( auto r = find_adjacency(); !r ) return std::unexpected( r.error() );
                m_out.region.assign( m_out.count, 0 );
                m_out.meshed.assign( m_out.count, 0 );
                if ( auto r = m_seeds.empty() ? mesh_by_nesting() : mesh_by_seeds(); !r )
                    return std::unexpected( r.error() );
                find_left_out();
                // A facet of a PLC can lie outside everything.
                if ( m_seeds.empty() && !m_out.left_out.empty() )
                {
                    const index_t facet = m_faces.at( m_out.left_out.front() );
                    return region_error( error_code::invalid_input,
                                         "input triangle " + std::to_string( facet ) +
                                             " does not border a meshed space (give region seeds to mesh the "
                                             "spaces it bounds)",
                                         { facet } );
                }
                return std::move( m_out );
            }

        private:
            // Fills m_facets.
            void find_facets();
            // Joins tetrahedra across faces that are no constraints. Component 0 is the
            // outside.
            void find_components();
            void flood( std::deque<index_t> queue, std::uint32_t component );
            // The spaces on both sides of each constraint face.
            [[nodiscard]] result<void> find_adjacency();
            // Meshes the spaces of depth 1, found by a breadth-first search from the
            // outside.
            [[nodiscard]] result<void> mesh_by_nesting();
            [[nodiscard]] result<void> mesh_by_seeds();
            [[nodiscard]] result<std::uint32_t> locate_seed( std::size_t k ) const;
            void find_left_out();

            [[nodiscard]] triple face( index_t t, std::size_t i ) const
            {
                return support::sorted( support::inward_face( m_tr.tet( t ).v, i ) );
            }
            [[nodiscard]] bool on_facet( index_t t, std::size_t i ) const { return ( m_facets[ t ] >> i & 1 ) != 0; }
            [[nodiscard]] index_t neighbor( index_t t, std::size_t i ) const { return m_tr.tet( t ).neighbor( i ); }
            [[nodiscard]] bool finite( index_t t ) const { return m_tr.alive( t ) && !m_tr.is_ghost( t ); }

            const triangulation& m_tr;
            const editing::face_map& m_faces;
            std::span<const region_seed> m_seeds;
            bool m_plc;
            unsigned m_threads;
            std::vector<std::uint8_t> m_facets; // per slot: bit i is set if face i is a constraint
            space_classification m_out;
            std::vector<std::vector<std::uint32_t>> m_adjacent; // per space
        };

        void space_classifier::find_facets()
        {
            m_facets.assign( m_tr.slot_count(), 0 );
            support::parallel_for( m_facets.size(), 4096, m_threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                                           for ( std::size_t i = 0; i < 4 && m_tr.alive( t ); ++i )
                                               if ( m_faces.count( face( t, i ) ) != 0 )
                                                   m_facets[ t ] = static_cast<std::uint8_t>( m_facets[ t ] | 1u << i );
                                   } );
        }

        void space_classifier::flood( std::deque<index_t> queue, std::uint32_t component )
        {
            for ( const index_t t : queue ) m_out.component[ t ] = component;
            while ( !queue.empty() )
            {
                const index_t t = queue.front();
                queue.pop_front();
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t next = neighbor( t, i );
                    if ( m_out.component[ next ] != no_component || on_facet( t, i ) ) continue;
                    m_out.component[ next ] = component;
                    queue.push_back( next );
                }
            }
        }

        void space_classifier::find_components()
        {
            const std::size_t slots = m_tr.slot_count();
            m_out.component.assign( slots, no_component );
            std::deque<index_t> ghosts;
            for ( index_t t = 0; t < slots; ++t )
                if ( m_tr.alive( t ) && m_tr.is_ghost( t ) ) ghosts.push_back( t );
            flood( std::move( ghosts ), outside_component );
            m_out.count = 1;
            for ( index_t t = 0; t < slots; ++t )
                if ( m_tr.alive( t ) && m_out.component[ t ] == no_component ) flood( { t }, m_out.count++ );
        }

        result<void> space_classifier::find_adjacency()
        {
            m_adjacent.resize( m_out.count );
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                if ( !finite( t ) ) continue;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    if ( !on_facet( t, i ) ) continue;
                    const std::uint32_t here = m_out.component[ t ], there = m_out.component[ neighbor( t, i ) ];
                    if ( here != there )
                    {
                        m_adjacent[ here ].push_back( there );
                        m_adjacent[ there ].push_back( here );
                    }
                    // A closed surface always separates two spaces.
                    else if ( !m_plc )
                    {
                        return std::unexpected( error{ error_code::internal_error,
                                                       "generate: both sides of an input face are the same space" } );
                    }
                }
            }
            return {};
        }

        result<void> space_classifier::mesh_by_nesting()
        {
            std::vector<int> depth( m_out.count, -1 );
            depth[ outside_component ] = 0;
            std::deque<std::uint32_t> queue{ outside_component };
            while ( !queue.empty() )
            {
                const std::uint32_t c = queue.front();
                queue.pop_front();
                if ( depth[ c ] >= 3 )
                    return region_error( error_code::unsupported_geometry,
                                         "surfaces nested more than two levels deep need region seeds" );
                m_out.meshed[ c ] = depth[ c ] == 1 ? 1 : 0;
                for ( const std::uint32_t d : m_adjacent[ c ] )
                {
                    if ( depth[ d ] >= 0 ) continue;
                    depth[ d ] = depth[ c ] + 1;
                    queue.push_back( d );
                }
            }
            return {};
        }

        result<void> space_classifier::mesh_by_seeds()
        {
            for ( std::size_t k = 0; k < m_seeds.size(); ++k )
            {
                const auto c = locate_seed( k );
                if ( !c ) return std::unexpected( c.error() );
                if ( m_out.meshed[ *c ] && m_out.region[ *c ] != m_seeds[ k ].region_id )
                    return region_error( error_code::invalid_input,
                                         "region seeds " + std::to_string( k ) +
                                             " and an earlier one select the same space with different region ids",
                                         { static_cast<index_t>( k ) } );
                m_out.region[ *c ] = m_seeds[ k ].region_id;
                m_out.meshed[ *c ] = 1;
            }
            return {};
        }

        // By the rounded bounding box, with a margin.
        bool may_contain( const triangulation& tr, index_t t, const point3d& p )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                double low = std::numeric_limits<double>::infinity(), high = -low;
                for ( const index_t v : tr.tet( t ).v )
                {
                    low = std::min( low, tr.store().approx( v )[ k ] );
                    high = std::max( high, tr.store().approx( v )[ k ] );
                }
                const double margin = 1e-9 * ( std::fabs( low ) + std::fabs( high ) ) + 1e-300;
                if ( !( p[ k ] >= low - margin && p[ k ] <= high + margin ) ) return false;
            }
            return true;
        }

        result<std::uint32_t> space_classifier::locate_seed( std::size_t k ) const
        {
            const point3d& p = m_seeds[ k ].point;
            const auto problem = [ k ]( const char* what )
            {
                return region_error( error_code::invalid_input, "region seed " + std::to_string( k ) + " " + what,
                                     { static_cast<index_t>( k ) } );
            };
            if ( !geometry::is_finite( p ) || !geometry::in_guaranteed_range( p ) )
                return problem( "has invalid coordinates" );
            std::uint32_t found = no_component;
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                if ( !finite( t ) || !may_contain( m_tr, t, p ) ) continue;
                bool inside = true;
                bool on_surface = false;
                for ( std::size_t i = 0; i < 4 && inside; ++i )
                {
                    const triple f = support::inward_face( m_tr.tet( t ).v, i );
                    const sign side = geometry::orient3d( m_tr.store(), f[ 0 ], f[ 1 ], f[ 2 ], p );
                    if ( side == sign::negative ) inside = false;
                    if ( side == sign::zero && on_facet( t, i ) ) on_surface = true;
                }
                if ( !inside ) continue;
                // p can be in several tetrahedra. It is on the surface if one of them has
                // it on a constraint face, or if they are in different spaces.
                if ( on_surface || ( found != no_component && found != m_out.component[ t ] ) )
                    return problem( "lies on the input surface" );
                found = m_out.component[ t ];
            }
            if ( found == no_component ) return problem( "lies outside the convex hull of the input" );
            if ( found == outside_component ) return problem( "lies outside all input surfaces" );
            return found;
        }

        void space_classifier::find_left_out()
        {
            for ( index_t t = 0; t < m_tr.slot_count(); ++t )
            {
                if ( !finite( t ) || m_out.meshed[ m_out.component[ t ] ] ) continue;
                for ( std::size_t i = 0; i < 4; ++i )
                    if ( on_facet( t, i ) && !m_out.meshed[ m_out.component[ neighbor( t, i ) ] ] )
                        m_out.left_out.push_back( face( t, i ) );
            }
        }
    } // namespace

    result<space_classification> classify_spaces( const triangulation& tr, const editing::face_map& constraint_faces,
                                                  std::span<const region_seed> seeds, bool plc, unsigned threads )
    {
        return space_classifier( tr, constraint_faces, seeds, plc, threads ).run();
    }
} // namespace tetramesh::detail
