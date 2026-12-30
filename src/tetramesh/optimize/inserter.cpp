#include "tetramesh/optimize/inserter.hpp"

#include "tetramesh/delaunay/point_editor.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <unordered_set>
#include <vector>

namespace tetramesh::optimize
{
    std::vector<vec> inserter::insertion_candidates( index_t t ) const
    {
        const auto centroid = [ & ]( index_t q )
        {
            const auto p = m_mesh.corners( m_mesh.tr().tet( q ).v );
            return scale( add( add( p[ 0 ], p[ 1 ] ), add( p[ 2 ], p[ 3 ] ) ), 0.25 );
        };
        const auto& tet = m_mesh.tr().tet( t );
        const vec center = centroid( t );
        double longest = 0;
        for_each_edge( tet.v,
                       [ & ]( index_t a, index_t b )
                       {
                           longest = std::max( longest, length( sub( m_mesh.position( a ), m_mesh.position( b ) ) ) );
                       } );
        std::vector<vec> directions;
        vec inward{ 0, 0, 0 }; // away from the input faces of t
        for ( std::size_t i = 0; i < 4; ++i )
        {
            const triple f = support::inward_face( tet.v, i );
            const index_t neighbor = tet.neighbor( i );
            if ( m_constraints.is_constraint( f ) )
            {
                // The normal points into t.
                const vec a = m_mesh.position( f[ 0 ] );
                const vec n = geometry::triangle_normal( a, m_mesh.position( f[ 1 ] ), m_mesh.position( f[ 2 ] ) );
                if ( const double l = length( n ); l > 0 ) inward = add( inward, scale( n, 1.0 / l ) );
            }
            else if ( m_mesh.is_tetrahedron( neighbor ) )
            {
                directions.push_back( sub( centroid( neighbor ), center ) );
            }
        }
        if ( dot( inward, inward ) > 0 ) directions.insert( directions.begin(), inward );
        std::vector<vec> candidates;
        for ( const vec& d : directions )
        {
            const double l = length( d );
            if ( !( l > 0 ) ) continue;
            const vec unit = scale( d, 1.0 / l );
            for ( double depth : { 0.25, 0.1, 0.5 } )
                candidates.push_back( add( center, scale( unit, depth * longest ) ) );
        }
        return candidates;
    }

    template <typename F>
    bool inserter::with_point( const vec& x, F&& f )
    {
        delaunay::point_editor points = m_mesh.points();
        const index_t p = points.add_interior( x );
        if ( p == invalid_index ) return false;
        if ( f( p ) ) return true;
        points.remove_last();
        return false;
    }

    bool inserter::insert_near( index_t t )
    {
        for ( const vec& x : insertion_candidates( t ) )
            if ( with_point( x,
                             [ & ]( index_t p )
                             {
                                 const auto region = region_seen_from( p, t );
                                 return region && commit( p, *region );
                             } ) )
                return true;
        return false;
    }

    bool inserter::rated_point::is_better_than( const rated_point& other ) const
    {
        if ( limits.kept != other.limits.kept ) return limits.kept;
        if ( limits.kept_by_new_edges != other.limits.kept_by_new_edges ) return limits.kept_by_new_edges;
        return limits.kept_by_new_edges ? quality > other.quality : limits.excess < other.limits.excess;
    }

    std::optional<inserter::rated_point> inserter::rate( const vec& x, index_t t )
    {
        std::optional<rated_point> rated;
        with_point( x,
                    [ & ]( index_t p )
                    {
                        if ( const auto region = region_seen_from( p, t ) )
                        {
                            const std::vector<index_t>& old = region->cavity.tets;
                            const double quality = m_measure.worst_quality( region->tets );
                            if ( quality > m_measure.worst_quality( old ) )
                                rated = { x, m_measure.limits_of_insertion( old, region->tets, p ), quality };
                        }
                        return false; // only a try
                    } );
        return rated;
    }

    std::optional<inserter::rated_point> inserter::best_candidate( index_t t )
    {
        std::optional<rated_point> best;
        for ( const vec& x : insertion_candidates( t ) )
            if ( const auto rated = rate( x, t ); rated && ( !best || rated->is_better_than( *best ) ) ) best = rated;
        return best;
    }

    void inserter::improve_position( rated_point& best, index_t t )
    {
        // Along the longest edge, across it in the plane of a face, and away from the face.
        const auto corners = m_mesh.corners( m_mesh.tr().tet( t ).v );
        vec along{}, normal{};
        for ( std::size_t i = 0; i < 4; ++i )
        {
            for ( std::size_t j = i + 1; j < 4; ++j )
                if ( const vec e = sub( corners[ j ], corners[ i ] ); dot( e, e ) > dot( along, along ) ) along = e;
            const vec n = geometry::triangle_normal( corners[ i ], corners[ ( i + 1 ) % 4 ], corners[ ( i + 2 ) % 4 ] );
            if ( dot( n, n ) > dot( normal, normal ) ) normal = n;
        }
        const double longest = length( along );
        if ( !( longest > 0 && length( normal ) > 0 ) ) return;
        along = scale( along, 1.0 / longest );
        normal = scale( normal, 1.0 / length( normal ) );
        const vec across = cross( normal, along );
        for ( const double step : { 0.1, 0.05, 0.025 } ) // parts of the longest edge
            for ( bool moved = true; moved; )
            {
                moved = false;
                for ( const vec& d : { along, across, normal } )
                    for ( const double side : { 1.0, -1.0 } )
                    {
                        const vec x = add( best.x, scale( d, side * step * longest ) );
                        const auto rated = rate( x, t );
                        if ( !rated || !rated->is_better_than( best ) ) continue;
                        best = *rated;
                        moved = true;
                    }
            }
    }

    bool inserter::insert_improving( index_t t )
    {
        std::optional<rated_point> best = best_candidate( t );
        if ( !best ) return false;
        improve_position( *best, t );
        return best->limits.kept_by_new_edges && with_point( best->x,
                                                             [ & ]( index_t p )
                                                             {
                                                                 const auto region = region_seen_from( p, t );
                                                                 return region && commit( p, *region );
                                                             } );
    }

    std::vector<index_t> inserter::grow_visible( index_t p, index_t t ) const
    {
        constexpr std::size_t max_region = 64;
        const delaunay::triangulation& tr = m_mesh.tr();
        std::vector<index_t> region{ t };
        for ( bool grown = true; grown; )
        {
            grown = false;
            for ( std::size_t k = 0; k < region.size(); ++k )
            {
                const auto tet = tr.tet( region[ k ] );
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t neighbor = tet.neighbor( i );
                    if ( std::find( region.begin(), region.end(), neighbor ) != region.end() ) continue;
                    const triple f = support::inward_face( tet.v, i );
                    if ( geometry::orient3d( tr.store(), f[ 0 ], f[ 1 ], f[ 2 ], p ) == geometry::sign::positive )
                        continue;
                    if ( m_constraints.is_constraint( f ) || !m_mesh.is_tetrahedron( neighbor ) ||
                         m_mesh.region_of( neighbor ) != m_mesh.region_of( t ) || region.size() >= max_region )
                        return {};
                    region.push_back( neighbor );
                    grown = true;
                }
            }
        }
        return region;
    }

    std::optional<inserter::star_region> inserter::region_seen_from( index_t p, index_t t ) const
    {
        star_region out;
        std::vector<index_t>& region = out.cavity.tets;
        region = grow_visible( p, t );
        if ( region.empty() ) return std::nullopt;
        std::unordered_set<std::uint64_t> new_edges;
        for ( index_t q : region )
        {
            const auto& tet = m_mesh.tr().tet( q );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const triple f = support::inward_face( tet.v, i );
                const index_t neighbor = tet.neighbor( i );
                if ( std::find( region.begin(), region.end(), neighbor ) != region.end() )
                {
                    if ( m_constraints.is_constraint( f ) ) return std::nullopt;
                    continue;
                }
                const tetrahedron_vertices n = replaced( tet.v, tet.v[ i ], p );
                if ( m_measure.quality( n ) < 0 ) return std::nullopt;
                out.tets.push_back( n );
                out.cavity.boundary.push_back( { f, q } );
                for_each_edge( n,
                               [ & ]( index_t a, index_t b )
                               {
                                   new_edges.insert( edge_key( a, b ) );
                               } );
            }
        }
        // Subsegments must stay.
        bool stay = true;
        for ( index_t q : region )
            for_each_edge( m_mesh.tr().tet( q ).v,
                           [ & ]( index_t a, index_t b )
                           {
                               const std::uint64_t k = edge_key( a, b );
                               if ( m_constraints.has_edge( k ) && !new_edges.count( k ) ) stay = false;
                           } );
        if ( !stay || !m_mesh.tr().can_commit( p, out.cavity ) ) return std::nullopt;
        return out;
    }

    bool inserter::commit( index_t p, const star_region& region )
    {
        const auto created = m_mesh.insert( p, region.cavity );
        if ( !created ) return false;
        m_context.touch( *created );
        return true;
    }
} // namespace tetramesh::optimize
