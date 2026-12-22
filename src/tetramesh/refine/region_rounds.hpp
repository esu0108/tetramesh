#pragma once

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/refine/spatial_regions.hpp"
#include "tetramesh/support/parallel.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::refine
{
    /// no_region for unused points.
    inline std::vector<region_id> vertex_regions( const geometry::point_store& store, const spatial_regions& split,
                                                  unsigned threads )
    {
        std::vector<region_id> vregion( store.size(), no_region );
        support::parallel_for( store.size(), std::size_t{ 1 } << 14, threads,
                               [ & ]( std::size_t b, std::size_t e )
                               {
                                   for ( std::size_t v = b; v < e; ++v )
                                   {
                                       const auto id = static_cast<index_t>( v );
                                       if ( store.kind( id ) != geometry::point_kind::unused )
                                           vregion[ v ] = split.region_of( store.approx( id ) );
                                   }
                               } );
        return vregion;
    }

    /// A parallel round by spatial regions: begin() reserves slots and points,
    /// for_each_region() runs a task per region, end() gives back what is left. The
    /// borders differ from round to round. A tetrahedron belongs to a region if its four
    /// vertices do.
    class region_round
    {
    public:
        region_round( delaunay::triangulation& tr, std::span<const geometry::point3d> centers, std::size_t regions,
                      std::size_t round_no, unsigned threads )
            : m_tr( tr ), m_split( centers, regions, round_no % 3 ),
              m_vertex_region( vertex_regions( tr.store(), m_split, threads ) ), m_context( regions ),
              m_threads( threads )
        {
        }
        region_round( const region_round& ) = delete;
        region_round& operator=( const region_round& ) = delete;

        [[nodiscard]] std::size_t count() const noexcept { return m_context.size(); }
        [[nodiscard]] region_id region_of( const geometry::point3d& p ) const noexcept
        {
            return m_split.region_of( p );
        }
        /// A region sets it for the points it adds.
        [[nodiscard]] std::vector<region_id>& vertex_region() noexcept { return m_vertex_region; }
        [[nodiscard]] const std::vector<region_id>& vertex_region() const noexcept { return m_vertex_region; }
        [[nodiscard]] delaunay::triangulation::region_context& context( std::size_t k ) noexcept
        {
            return m_context[ k ];
        }

        void begin( std::span<const std::size_t> tetrahedron_slots, std::span<const std::size_t> point_slots,
                    std::span<const std::size_t> segment_slots = {}, std::span<const std::size_t> facet_slots = {} )
        {
            m_tr.begin_round( m_context, tetrahedron_slots, point_slots, segment_slots, facet_slots );
            m_vertex_region.resize( m_tr.store().size(), no_region );
        }
        /// In parallel.
        template <typename F>
        void for_each_region( F&& task ) const
        {
            support::parallel_for( count(), 1, m_threads,
                                   [ & ]( std::size_t b, std::size_t e )
                                   {
                                       for ( std::size_t k = b; k < e; ++k ) task( k );
                                   } );
        }
        void end() { m_tr.end_round( m_context ); }

    private:
        delaunay::triangulation& m_tr;
        spatial_regions m_split;
        std::vector<region_id> m_vertex_region;
        std::vector<delaunay::triangulation::region_context> m_context;
        unsigned m_threads;
    };
} // namespace tetramesh::refine
