#include "tetramesh/refine/optimizer_class.hpp"

#include "tetramesh/quality_internal.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <vector>

namespace tetramesh::refine::optimizing
{
    optimizer::optimizer( working_mesh& mesh, const optimize_options& options )
        : m_mesh( mesh ), m_options( options ), m_constraints( mesh ), m_measure( mesh, options ),
          m_threshold( std::sin( options.min_dihedral_deg * std::numbers::pi / 180.0 ) )
    {
        m_mesh.ensure_slots();
    }

    optimizer::optimizer( optimizer& main, optimizer_region& region )
        : m_mesh( main.m_mesh ), m_options( main.m_options ), m_constraints( main.m_mesh ), m_measure( main.m_measure ),
          m_threshold( main.m_threshold ), m_region( &region ), m_attempts( main.m_attempts )
    {
    }

    result<optimize_statistics> optimizer::run()
    {
        m_stats.min_dihedral_before = min_dihedral();
        m_stats.inverted_before = count_inverted();
        for ( std::size_t pass = 0; pass < m_options.max_passes; ++pass )
            if ( run_pass() == 0 ) break;
        if ( m_options.repair_only )
            m_stats.repair_insertions = insert_for_repair();
        else if ( m_options.insertion )
        {
            m_stats.insertions = insert_for_quality();
            if ( m_stats.insertions > 0 ) run_pass();
        }
        m_stats.min_dihedral_after = min_dihedral();
        m_stats.inverted_after = count_inverted();
        return m_stats;
    }

    std::size_t optimizer::run_pass()
    {
        ++m_stats.passes;
        m_attempts.forget_stale();
        const std::vector<work_item> work = poor_tetrahedra();
        if ( rounds_worthwhile( work.size() ) ) return parallel_pass( work );
        std::size_t changes = 0;
        for ( const work_item& w : work ) changes += process( w.t ) ? 1u : 0u;
        return changes;
    }

    std::vector<char> optimizer::vertices_to_repair() const
    {
        std::vector<char> near( m_mesh.tr.store().size(), 0 );
        for ( index_t t = 0; t < m_mesh.tr.slot_count(); ++t )
            if ( is_inverted( t ) )
                for ( index_t v : m_mesh.tr.tet( t ).v ) near[ v ] = 1;
        return near;
    }

    std::vector<work_item> optimizer::poor_tetrahedra() const
    {
        const std::vector<char> near = m_options.repair_only ? vertices_to_repair() : std::vector<char>();
        // In the order of the slots.
        const auto parts = support::map_chunks<std::vector<work_item>>(
            m_mesh.tr.slot_count(), 4096, m_options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                std::vector<work_item> part;
                for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                {
                    if ( !m_mesh.usable( t ) ) continue;
                    const auto& v = m_mesh.tr.tet( t ).v;
                    if ( m_options.repair_only && !near[ v[ 0 ] ] && !near[ v[ 1 ] ] && !near[ v[ 2 ] ] &&
                         !near[ v[ 3 ] ] )
                        continue;
                    if ( const double q = m_measure.quality( v ); q < m_threshold ) part.push_back( { q, t } );
                }
                return part;
            } );
        std::vector<work_item> work;
        for ( const auto& part : parts ) work.insert( work.end(), part.begin(), part.end() );
        std::sort( work.begin(), work.end() );
        return work;
    }

    bool optimizer::process( index_t t )
    {
        if ( !m_mesh.usable( t ) ) return false; // replaced earlier in this pass
        if ( m_measure.quality( m_mesh.tr.tet( t ).v ) >= m_threshold ) return false;
        if ( m_options.flips && ( remove_face( t ) || remove_some_edge( t ) ) ) return true;
        return m_options.smoothing && smooth( t );
    }

    std::size_t optimizer::insert_for_quality()
    {
        const auto on_surface = [ & ]( index_t v )
        {
            return m_mesh.tr.store().kind( v ) != geometry::point_kind::interior;
        };
        std::vector<work_item> work = poor_tetrahedra();
        std::erase_if( work,
                       [ & ]( const work_item& w )
                       {
                           const auto& v = m_mesh.tr.tet( w.t ).v;
                           return !std::all_of( v.begin(), v.end(), on_surface );
                       } );
        std::size_t inserted = 0;
        for ( const work_item& w : work )
            if ( m_mesh.usable( w.t ) && m_measure.quality( m_mesh.tr.tet( w.t ).v ) < m_threshold &&
                 insert_improving( w.t ) )
                ++inserted;
        return inserted;
    }

    std::size_t optimizer::insert_for_repair()
    {
        std::size_t inserted = 0;
        for ( index_t t = 0; t < m_mesh.tr.slot_count(); ++t )
            if ( is_inverted( t ) && insert_near( t ) ) ++inserted;
        return inserted;
    }

    std::size_t optimizer::count_inverted() const
    {
        std::size_t n = 0;
        for ( index_t t = 0; t < m_mesh.tr.slot_count(); ++t ) n += is_inverted( t ) ? 1u : 0u;
        return n;
    }

    double optimizer::min_dihedral() const
    {
        const std::vector<double> parts = support::map_chunks<double>(
            m_mesh.tr.slot_count(), 4096, m_options.threads,
            [ & ]( std::size_t begin, std::size_t end )
            {
                double smallest = 180;
                for ( auto t = static_cast<index_t>( begin ); t < end; ++t )
                {
                    if ( !m_mesh.usable( t ) ) continue;
                    const auto p = m_mesh.corners( m_mesh.tr.tet( t ).v );
                    smallest = std::min( smallest, detail::min_dihedral_of( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] ) );
                }
                return smallest;
            } );
        double smallest = 180;
        for ( double x : parts ) smallest = std::min( smallest, x );
        return smallest;
    }

    void optimizer::touch_vertices( std::span<const index_t> tets )
    {
        for ( index_t t : tets )
            for ( index_t v : m_mesh.tr.tet( t ).v )
                if ( v != delaunay::infinite_vertex ) m_attempts.touch( v );
    }

    bool optimizer::replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets )
    {
        for ( const tetrahedron_vertices& v : tets )
            if ( !m_mesh.is_positive( v ) ) return false;
        if ( m_region != nullptr && m_region->context->slots_left() < tets.size() )
        {
            m_region->foreign = true; // no slots left: the next round
            return false;
        }
        const tetrahedron_space space = m_mesh.space( old.front() );
        std::vector<index_t> created;
        if ( !m_mesh.tr.replace_tetrahedra( old, tets, &created, m_region != nullptr ? m_region->context : nullptr ) )
            return false;
        // These include all vertices of the old ones.
        touch_vertices( created );
        m_mesh.ensure_slots();
        for ( index_t t : created ) m_mesh.set_space( t, space );
        return true;
    }
} // namespace tetramesh::refine::optimizing

namespace tetramesh::refine
{
    result<optimize_statistics> optimize( working_mesh& mesh, const optimize_options& options )
    {
        return optimizing::optimizer( mesh, options ).run();
    }
} // namespace tetramesh::refine
