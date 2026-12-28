#pragma once
// Parallel rounds: the mesh is divided into spatial regions, and each region is changed by
// a task of its own. A tetrahedron belongs to a region if all its vertices do; those at the
// borders are left alone. The borders differ from round to round.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/rounds/spatial_regions.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::rounds
{
    /// How many regions the rounds of an algorithm use. The result depends on it, but not on
    /// the number of threads.
    struct region_options
    {
        std::size_t number = 0; ///< 0: automatic, 1: no rounds
        // For automatic regions. Most operations in a small region would cross its borders.
        std::size_t min_work = 512;
        std::size_t min_vertices = 1;

        /// With fewer pieces of work than this, a round is not worth it.
        [[nodiscard]] std::size_t threshold() const
        {
            return number > 1 ? 16 * number : 2 * std::max<std::size_t>( min_work, 1 );
        }
        /// The number of regions for this much work. Less than 2: no round. previous: that of the
        /// round before, 0 for the first one. Automatic regions become fewer and larger from round
        /// to round, so that more of the work that crossed the borders lies inside of one.
        [[nodiscard]] std::size_t count( std::size_t work, std::size_t vertices, std::size_t previous = 0 ) const
        {
            if ( number == 1 || work < threshold() ) return 1;
            if ( number != 0 ) return std::min<std::size_t>( number, no_region );
            constexpr std::size_t most = 32, enough = 4;
            const std::size_t by_work = work / std::max<std::size_t>( min_work, 1 );
            const std::size_t by_vertices = vertices / std::max<std::size_t>( min_vertices, 1 );
            const std::size_t limit = previous == 0 ? most : std::max( std::min( previous, enough ), previous / 2 );
            return std::clamp<std::size_t>( std::min( by_work, by_vertices ), 1, limit );
        }
    };

    /// What the task of a region may change.
    struct round_region
    {
        region_id id = no_region;
        /// The region of every point. A task adds the entries of its new points.
        std::vector<region_id>* vertex_region = nullptr;
        /// For the changes to the triangulation.
        delaunay::triangulation::region_context* context = nullptr;
        /// All its points are inside.
        geometry::bounding_box bounds;

        /// The infinite vertex belongs to every region.
        [[nodiscard]] bool owns( index_t v ) const
        {
            return v == delaunay::infinite_vertex || ( *vertex_region )[ v ] == id;
        }
        [[nodiscard]] bool owns( std::span<const index_t> vertices ) const
        {
            return std::all_of( vertices.begin(), vertices.end(),
                                [ & ]( index_t v )
                                {
                                    return owns( v );
                                } );
        }
    };

    /// One round. begin() reserves room for new tetrahedra and points, for_each_region() runs
    /// the tasks, and end() gives back what they did not use.
    class region_round
    {
    public:
        /// places: where the work is. Each region gets about the same number of them.
        /// number: that of the round, which decides about the borders.
        region_round( editing::constrained_mesh& mesh, std::span<const geometry::point3d> places, std::size_t regions,
                      std::size_t number, unsigned threads )
            : m_mesh( mesh ), m_split( places, regions, number % 3, threads ),
              m_vertex_region( mesh.tr().store().size(), no_region ), m_context( regions ), m_threads( threads )
        {
            const geometry::point_store& store = mesh.tr().store();
            support::parallel_for( store.size(), std::size_t{ 1 } << 14, threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                                           if ( store.kind( v ) != geometry::point_kind::unused )
                                               m_vertex_region[ v ] = m_split.region_of( store.approx( v ) );
                                   } );
        }
        region_round( const region_round& ) = delete;
        region_round& operator=( const region_round& ) = delete;

        [[nodiscard]] std::size_t count() const noexcept { return m_context.size(); }
        [[nodiscard]] region_id region_of( const geometry::point3d& p ) const noexcept
        {
            return m_split.region_of( p );
        }
        [[nodiscard]] round_region region( std::size_t k )
        {
            return { static_cast<region_id>( k ), &m_vertex_region, &m_context[ k ],
                     m_split.bounds( static_cast<region_id>( k ) ) };
        }

        // The arguments have a number for each region. points: of every kind.
        void begin( std::span<const std::size_t> tetrahedra, std::span<const std::size_t> points,
                    std::span<const std::size_t> segment_points = {}, std::span<const std::size_t> facet_points = {} )
        {
            m_mesh.begin_round( m_context, tetrahedra, points, segment_points, facet_points );
            m_vertex_region.resize( m_mesh.tr().store().size(), no_region );
        }
        /// Calls task( k ) for every region k, in parallel.
        template <typename F>
        void for_each_region( F&& task ) const
        {
            support::parallel_for( count(), 1, m_threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t k = begin; k < end; ++k ) task( k );
                                   } );
        }
        void end() { m_mesh.end_round( m_context ); }

    private:
        editing::constrained_mesh& m_mesh;
        spatial_regions m_split;
        std::vector<region_id> m_vertex_region;
        std::vector<delaunay::triangulation::region_context> m_context;
        unsigned m_threads;
    };
} // namespace tetramesh::rounds
