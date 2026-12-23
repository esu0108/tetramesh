#include "tetramesh/adapt/coarsener.hpp"
#include "tetramesh/delaunay/point_editor.hpp"

#include "tetramesh/quality_internal.hpp"
#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/rounds/work_shares.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::remesh
{
    namespace
    {
        using geometry::point_kind;

        struct short_edge
        {
            double ratio; // length / h at the midpoint
            index_t a, b; // a < b
        };

        // The end with the lower rank is removed.
        enum class boundary_rank
        {
            interior,
            facet,
            segment,
            fixed, // input points stay
        };

        struct coarsener_region
        {
            rounds::round_region round;
            constraint_changes changes;
            bool foreign = false; // the contraction needs another region or more slots
        };

        struct worst_quality
        {
            double dihedral = 180;
            double ratio = 0;
            double size = 0;
        };

        class coarsener
        {
        public:
            // removed: per point, shared by the regions.
            coarsener( working_mesh& mesh, const coarsen_options& options, std::vector<char>& removed,
                       coarsener_region* region = nullptr )
                : m_mesh( mesh ), m_options( options ), m_removed( removed ), m_region( region ),
                  m_constraints( mesh, region != nullptr ? &region->changes : nullptr )
            {
            }

            coarsen_statistics run();

        private:
            // Shortest first, relative to h.
            std::vector<short_edge> short_edges() const;
            // Returns the number of contractions.
            std::size_t run_pass( std::span<const short_edge> edges, std::size_t pass );
            // todo: positions in `edges`, ascending. Returns those not settled.
            std::vector<std::size_t> parallel_round( std::span<const short_edge> edges,
                                                     std::span<const std::size_t> todo, std::size_t regions,
                                                     std::size_t number, std::size_t& done );
            void merge( const coarsener& region );

            boundary_rank rank( index_t v ) const;
            bool contract_edge( const short_edge& e );
            // Contracts the edge vu onto u.
            bool contract( index_t v, index_t u );
            bool reject( std::size_t& count )
            {
                ++count;
                return false;
            }
            // In a round: if false, the edge is left for later.
            bool owns_star();
            bool has_slots();

            // The neighbors of a vertex on its segment.
            struct subsegments
            {
                input_segment segment;
                std::array<index_t, 2> ends;
            };
            // v is on no segment, or the contraction goes along it. Sets m_subsegments.
            bool segment_rule( index_t v, index_t u );
            // v is on no facet, or the contraction goes along an edge in it. Sets
            // m_subfacets.
            bool facet_rule( index_t v, index_t u );

            // The tetrahedra around v without u, with v replaced by u.
            void contract_star( index_t v, index_t u );
            // The limits hold, or are no worse than before.
            bool keeps_targets() const;
            void measure( const tetrahedron_vertices& v, std::int32_t region, worst_quality& q ) const;
            // Updates the spaces and the constraints.
            void update_after( index_t v, index_t u );

            working_mesh& m_mesh;
            const coarsen_options& m_options;
            std::vector<char>& m_removed;
            coarsener_region* m_region;
            constraint_table m_constraints;
            coarsen_statistics m_stats;

            struct subfacet
            {
                triple face; // sorted
                index_t facet;
                bool with_u;
            };
            std::vector<index_t> m_star, m_neighbors, m_created;
            std::optional<subsegments> m_subsegments;
            std::vector<subfacet> m_subfacets;
            std::vector<tetrahedron_vertices> m_new;
            std::vector<tetrahedron_space> m_spaces;
        };

        coarsen_statistics coarsener::run()
        {
            for ( std::size_t pass = 0; pass < m_options.max_passes; ++pass )
            {
                const std::vector<short_edge> edges = short_edges();
                m_stats.short_edges += edges.size();
                if ( edges.empty() ) break;
                ++m_stats.passes;
                if ( run_pass( edges, m_options.first_pass + pass ) == 0 ) break;
            }
            return m_stats;
        }

        std::vector<short_edge> coarsener::short_edges() const
        {
            std::vector<short_edge> out;
            for ( const auto& [ key, region ] : m_mesh.meshed_edges() )
            {
                const auto [ a, b ] = edge_vertices( key );
                if ( rank( a ) == boundary_rank::fixed && rank( b ) == boundary_rank::fixed ) continue;
                const double ratio = m_options.target.edge_ratio( m_mesh.position( a ), m_mesh.position( b ), region );
                if ( ratio < m_options.min_edge_ratio ) out.push_back( { ratio, a, b } );
            }
            std::sort( out.begin(), out.end(),
                       []( const short_edge& x, const short_edge& y )
                       {
                           if ( x.ratio != y.ratio ) return x.ratio < y.ratio;
                           return x.a != y.a ? x.a < y.a : x.b < y.b;
                       } );
            return out;
        }

        std::size_t coarsener::run_pass( std::span<const short_edge> edges, std::size_t pass )
        {
            // The regions change every round, so that edges at their borders get inside;
            // what is left is done sequentially.
            constexpr std::size_t max_rounds = 3;
            m_options.progress.expect( edges.size() );
            std::size_t done = 0;
            std::vector<std::size_t> rest( edges.size() );
            std::iota( rest.begin(), rest.end(), std::size_t{ 0 } );
            std::size_t regions = m_options.regions.count( edges.size(), m_mesh.tr.store().size() );
            for ( std::size_t round = 0; round < max_rounds && regions >= 2 && rest.size() >= 2 * regions; ++round )
            {
                rest = parallel_round( edges, rest, regions, max_rounds * pass + round, done );
                regions = round == 0 ? std::max<std::size_t>( regions / 4, 2 ) : 2;
            }
            for ( const std::size_t i : rest ) done += contract_edge( edges[ i ] ) ? 1u : 0u;
            return done;
        }

        std::vector<std::size_t> coarsener::parallel_round( std::span<const short_edge> edges,
                                                            std::span<const std::size_t> todo, std::size_t regions,
                                                            std::size_t number, std::size_t& done )
        {
            struct region_work
            {
                coarsener_region region;
                std::unique_ptr<coarsener> worker;
                std::size_t done = 0;
            };
            std::vector<vec> middles;
            middles.reserve( todo.size() );
            for ( const std::size_t i : todo )
                middles.push_back(
                    scale( add( m_mesh.position( edges[ i ].a ), m_mesh.position( edges[ i ].b ) ), 0.5 ) );
            rounds::region_round round( m_mesh.tr, middles, regions, number, m_options.threads );
            std::vector<rounds::work_share> shares =
                rounds::share_work( round, todo, middles,
                                    [ & ]( const rounds::round_region& region, std::size_t i )
                                    {
                                        return region.owns( edges[ i ].a ) && region.owns( edges[ i ].b );
                                    } );
            // New slots are taken before the old ones are released. If they do not
            // suffice, the edge waits.
            constexpr std::size_t slots_per_region = 4096;
            round.begin( std::vector<std::size_t>( regions, slots_per_region ),
                         std::vector<std::size_t>( regions, 0 ) );
            m_mesh.ensure_slots();
            std::vector<region_work> parts( regions );
            round.for_each_region(
                [ & ]( std::size_t k )
                {
                    region_work& part = parts[ k ];
                    part.region.round = round.region( k );
                    part.worker = std::make_unique<coarsener>( m_mesh, m_options, m_removed, &part.region );
                    shares[ k ].run(
                        [ & ]( std::size_t i )
                        {
                            part.region.foreign = false;
                            if ( !part.worker->contract_edge( edges[ i ] ) ) return !part.region.foreign;
                            ++part.done;
                            return true;
                        } );
                } );
            round.end();
            for ( const region_work& part : parts )
            {
                part.region.changes.apply_to( m_mesh );
                merge( *part.worker );
                done += part.done;
            }
            ++m_stats.parallel_rounds;
            return rounds::left_items( shares );
        }

        void coarsener::merge( const coarsener& region )
        {
            const coarsen_statistics& s = region.m_stats;
            m_stats.removed_interior += s.removed_interior;
            m_stats.removed_facet += s.removed_facet;
            m_stats.removed_segment += s.removed_segment;
            m_stats.rejected_boundary += s.rejected_boundary;
            m_stats.rejected_quality += s.rejected_quality;
            m_stats.rejected_invalid += s.rejected_invalid;
        }

        boundary_rank coarsener::rank( index_t v ) const
        {
            switch ( m_mesh.tr.store().kind( v ) )
            {
            case point_kind::interior:
                return boundary_rank::interior;
            case point_kind::facet:
                return boundary_rank::facet;
            case point_kind::segment:
                return boundary_rank::segment;
            default:
                return boundary_rank::fixed;
            }
        }

        bool coarsener::contract_edge( const short_edge& e )
        {
            m_options.progress.advance();
            if ( m_removed[ e.a ] || m_removed[ e.b ] ) return false;
            const boundary_rank a = rank( e.a ), b = rank( e.b );
            if ( a < b ) return contract( e.a, e.b );
            if ( b < a ) return contract( e.b, e.a );
            return contract( e.b, e.a ) || contract( e.a, e.b );
        }

        bool coarsener::contract( index_t v, index_t u )
        {
            const boundary_rank removed_rank = rank( v );
            if ( removed_rank == boundary_rank::fixed ) return false;
            m_mesh.tr.star_with_ghosts( v, m_star );
            if ( !owns_star() ) return false;
            m_mesh.tr.neighbors( v, m_neighbors );
            if ( !std::binary_search( m_neighbors.begin(), m_neighbors.end(), u ) ) return false; // the edge is gone
            if ( !segment_rule( v, u ) || !facet_rule( v, u ) ) return reject( m_stats.rejected_boundary );
            contract_star( v, u );
            if ( !keeps_targets() ) return reject( m_stats.rejected_quality );
            if ( !has_slots() ) return false;
            if ( !m_mesh.tr.replace_tetrahedra( m_star, m_new, &m_created,
                                                m_region != nullptr ? m_region->round.context : nullptr, v ) )
                return reject( m_stats.rejected_invalid );
            update_after( v, u );
            ++( removed_rank == boundary_rank::interior ? m_stats.removed_interior
                : removed_rank == boundary_rank::facet  ? m_stats.removed_facet
                                                        : m_stats.removed_segment );
            delaunay::point_editor( m_mesh.tr ).remove( v );
            m_removed[ v ] = 1;
            return true;
        }

        bool coarsener::owns_star()
        {
            if ( m_region == nullptr ) return true;
            for ( const index_t t : m_star )
                if ( !m_region->round.owns( m_mesh.tr.tet( t ).v ) )
                {
                    m_region->foreign = true;
                    return false;
                }
            return true;
        }

        bool coarsener::has_slots()
        {
            if ( m_region == nullptr || m_region->round.context->slots_left() >= m_new.size() ) return true;
            m_region->foreign = true;
            return false;
        }

        bool coarsener::segment_rule( index_t v, index_t u )
        {
            m_subsegments.reset();
            std::size_t count = 0;
            for ( const index_t w : m_neighbors )
            {
                const input_segment* segment = m_constraints.find_edge( edge_key( v, w ) );
                if ( segment == nullptr ) continue;
                if ( count == 0 ) m_subsegments = subsegments{ *segment, { w, invalid_index } };
                if ( count == 1 ) m_subsegments->ends[ 1 ] = w;
                if ( *segment != m_subsegments->segment ) return false;
                ++count;
            }
            if ( count == 0 ) return true;
            return count == 2 && ( m_subsegments->ends[ 0 ] == u || m_subsegments->ends[ 1 ] == u );
        }

        bool coarsener::facet_rule( index_t v, index_t u )
        {
            m_subfacets.clear();
            for ( const index_t t : m_star )
            {
                if ( m_mesh.tr.is_ghost( t ) ) continue;
                const auto& tv = m_mesh.tr.tet( t ).v;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    if ( tv[ i ] == v ) continue;
                    const triple f = support::sorted( support::inward_face( tv, i ) );
                    if ( const index_t* facet = m_constraints.find_face( f ) )
                        m_subfacets.push_back( { f, *facet, f[ 0 ] == u || f[ 1 ] == u || f[ 2 ] == u } );
                }
            }
            if ( m_subsegments ) return true;
            if ( m_subfacets.empty() ) return rank( v ) == boundary_rank::interior;
            const index_t facet = m_subfacets.front().facet;
            return std::all_of( m_subfacets.begin(), m_subfacets.end(),
                                [ & ]( const subfacet& f )
                                {
                                    return f.facet == facet;
                                } ) &&
                   std::any_of( m_subfacets.begin(), m_subfacets.end(),
                                []( const subfacet& f )
                                {
                                    return f.with_u;
                                } );
        }

        void coarsener::contract_star( index_t v, index_t u )
        {
            m_new.clear();
            m_spaces.clear();
            for ( const index_t t : m_star )
            {
                const auto& tv = m_mesh.tr.tet( t ).v;
                if ( has_vertex( tv, u ) ) continue;
                m_new.push_back( replaced( tv, v, u ) );
                m_spaces.push_back( m_mesh.space( t ) );
            }
        }

        void coarsener::measure( const tetrahedron_vertices& v, std::int32_t region, worst_quality& q ) const
        {
            const auto m = m_options.target.measure( m_mesh.corners( v ), region );
            q.dihedral = std::min( q.dihedral,
                                   detail::min_dihedral_of( m.space[ 0 ], m.space[ 1 ], m.space[ 2 ], m.space[ 3 ] ) );
            q.ratio = std::max( q.ratio, m.shape.radius_edge_ratio );
            q.size = std::max( q.size, m.size );
        }

        bool coarsener::keeps_targets() const
        {
            const auto measured = [ & ]( std::size_t j )
            {
                return m_spaces[ j ].meshed && is_finite( m_new[ j ] );
            };
            // The cheap test, which rejects most.
            for ( std::size_t j = 0; j < m_new.size(); ++j )
                if ( measured( j ) && !m_mesh.is_positive_rounded( m_new[ j ] ) ) return false;
            worst_quality after;
            for ( std::size_t j = 0; j < m_new.size(); ++j )
                if ( measured( j ) ) measure( m_new[ j ], m_spaces[ j ].region, after );
            const double max_ratio = m_options.max_radius_edge_ratio;
            const auto within = [ & ]( double dihedral, double ratio, double size )
            {
                return after.dihedral >= dihedral && ( max_ratio <= 0 || after.ratio <= ratio ) && after.size <= size;
            };
            if ( within( m_options.min_dihedral_deg, max_ratio, 1.0 ) ) return true;
            worst_quality before;
            for ( const index_t t : m_star )
            {
                if ( !m_mesh.usable( t ) ) continue;
                const auto& v = m_mesh.tr.tet( t ).v;
                if ( m_mesh.is_positive_rounded( v ) )
                    measure( v, m_mesh.region[ t ], before );
                else
                    before.dihedral = -1;
            }
            return within( std::min( before.dihedral, m_options.min_dihedral_deg ), std::max( before.ratio, max_ratio ),
                           std::max( before.size, 1.0 ) );
        }

        void coarsener::update_after( index_t v, index_t u )
        {
            m_mesh.ensure_slots();
            for ( std::size_t j = 0; j < m_created.size(); ++j ) m_mesh.set_space( m_created[ j ], m_spaces[ j ] );
            // Each subfacet was found from both sides.
            for ( const subfacet& f : m_subfacets ) m_constraints.erase_face( f.face );
            for ( const subfacet& f : m_subfacets )
            {
                if ( f.with_u ) continue;
                triple g = f.face;
                std::replace( g.begin(), g.end(), v, u );
                m_constraints.set_face( support::sorted( g ), f.facet );
            }
            if ( m_subsegments )
            {
                const auto [ a, b ] = m_subsegments->ends;
                m_constraints.erase_edge( edge_key( v, a ) );
                m_constraints.erase_edge( edge_key( v, b ) );
                m_constraints.set_edge( edge_key( a == u ? b : a, u ), m_subsegments->segment );
            }
        }
    } // namespace

    result<coarsen_statistics> coarsen( working_mesh& mesh, const coarsen_options& options )
    {
        if ( !options.target.has_lengths() )
            return error{ error_code::invalid_input, "coarsen: a size field or a metric is required" };
        mesh.ensure_slots();
        std::vector<char> removed( mesh.tr.store().size(), 0 );
        return coarsener( mesh, options, removed ).run();
    }
} // namespace tetramesh::remesh
