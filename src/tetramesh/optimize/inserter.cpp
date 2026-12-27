#include "tetramesh/optimize/inserter.hpp"

#include "tetramesh/delaunay/point_editor.hpp"

#include <algorithm>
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
            const auto p = m_mesh.corners( m_mesh.tr.tet( q ).v );
            return scale( add( add( p[ 0 ], p[ 1 ] ), add( p[ 2 ], p[ 3 ] ) ), 0.25 );
        };
        const auto& tet = m_mesh.tr.tet( t );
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
        delaunay::point_editor points( m_mesh.tr );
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

    bool inserter::insert_improving( index_t t )
    {
        double best_quality = -1;
        std::optional<vec> best;
        for ( const vec& x : insertion_candidates( t ) )
            with_point( x,
                        [ & ]( index_t p )
                        {
                            const auto region = region_seen_from( p, t );
                            if ( !region ) return false;
                            const double q = m_measure.worst_quality( region->tets );
                            if ( q > best_quality && q > m_measure.worst_quality( region->cavity.tets ) &&
                                 m_measure.keeps_limits( region->cavity.tets, region->tets ) )
                            {
                                best_quality = q;
                                best = x;
                            }
                            return false; // only a try
                        } );
        return best && with_point( *best,
                                   [ & ]( index_t p )
                                   {
                                       const auto region = region_seen_from( p, t );
                                       return region && commit( p, *region );
                                   } );
    }

    std::vector<index_t> inserter::grow_visible( index_t p, index_t t ) const
    {
        constexpr std::size_t max_region = 64;
        const delaunay::triangulation& tr = m_mesh.tr;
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
                         m_mesh.region[ neighbor ] != m_mesh.region[ t ] || region.size() >= max_region )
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
            const auto& tet = m_mesh.tr.tet( q );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const triple f = support::inward_face( tet.v, i );
                const index_t neighbor = tet.neighbor( i );
                if ( std::find( region.begin(), region.end(), neighbor ) != region.end() )
                {
                    if ( m_constraints.is_constraint( f ) ) return std::nullopt;
                    continue;
                }
                // replace_tetrahedra() checks the rest.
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
            for_each_edge( m_mesh.tr.tet( q ).v,
                           [ & ]( index_t a, index_t b )
                           {
                               const std::uint64_t k = edge_key( a, b );
                               if ( m_constraints.has_edge( k ) && !new_edges.count( k ) ) stay = false;
                           } );
        if ( !stay ) return std::nullopt;
        return out;
    }

    bool inserter::commit( index_t p, const star_region& region )
    {
        const std::int32_t in_region = m_mesh.region[ region.cavity.tets.front() ];
        const auto created = m_mesh.tr.commit_cavity( p, region.cavity );
        if ( !created ) return false;
        m_context.touch( *created );
        m_mesh.ensure_slots();
        for ( index_t q : *created ) m_mesh.region[ q ] = in_region;
        return true;
    }
} // namespace tetramesh::optimize
